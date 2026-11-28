"""Pack the original general motif workbooks into byte-verified ZIP volumes."""

import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
from zipfile import ZIP_DEFLATED, ZipFile


def pack(folder):
    files = sorted(folder.glob('*.xlsx'))
    if not files:
        raise ValueError('No unpacked general motif workbooks found.')
    manifest = folder / 'manifest.json.gz'
    if manifest.is_file():
        with gzip.open(manifest,'rt',encoding='utf-8') as stream:
            previous = set(json.load(stream)['members'])
        if not previous <= {path.name for path in files}:
            raise ValueError('Extract all existing ZIP members before repacking the general library.')
    member_to_archive = {}
    protein_to_members = {}
    digests = {}
    # The revised workbooks store sequence_id in column B as inline strings.
    protein_cell = re.compile(rb'<c r="B\d+" t="inlineStr"><is><t[^>]*>([^<]+)</t></is></c>')
    number, size, archive = 0, 0, None
    try:
        for source in files:
            data = source.read_bytes()
            if archive is None or size + len(data) > 24_000_000:
                if archive is not None:
                    archive.close()
                number += 1
                size = 0
                archive = ZipFile(folder / f'general-{number:02}.zip', 'w', ZIP_DEFLATED)
            archive.writestr(source.name, data)
            size += len(data)
            member_to_archive[source.name] = Path(archive.filename).name
            digests[source.name] = hashlib.sha256(data).hexdigest()
            if source.name == 'index.xlsx':
                continue
            with ZipFile(BytesIO(data)) as workbook:
                xml = workbook.read('xl/worksheets/sheet1.xml')
            values = set(protein_cell.findall(xml))
            if b'sequence_id' not in values:
                raise ValueError(f'Unexpected sequence ID column in {source.name}')
            for value in sorted(values - {b'sequence_id'}):
                protein_to_members.setdefault(value.decode(), []).append(source.name)
    finally:
        if archive is not None:
            archive.close()
    for filename in sorted(set(member_to_archive.values())):
        path = folder / filename
        if path.stat().st_size >= 25_000_000:
            raise ValueError(f'{filename} exceeds the upload budget')
        with ZipFile(path) as packed:
            for name in packed.namelist():
                assert hashlib.sha256(packed.read(name)).hexdigest() == digests[name], name
    with gzip.open(manifest, 'wt', encoding='utf-8') as stream:
        json.dump({'members': member_to_archive, 'protein_index': protein_to_members,
                   'sha256': digests}, stream, sort_keys=True, ensure_ascii=False)
    print(f'Verified {len(files)} workbooks in {number} archives, {len(protein_to_members)} indexed IDs.')


if __name__ == '__main__':
    pack(Path(__file__).resolve().parents[1] / 'files/motif_library/general')
