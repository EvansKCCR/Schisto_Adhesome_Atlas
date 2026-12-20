"""Common family names for comparative figures, independent of audited assignments."""
import re


def _key(value):
    return re.sub(r'[^\w]+|_', ' ', str(value).casefold()).strip()


# Prefixes identify named families in the audited labels. Related but distinct
# molecular families (e.g. Src and SRCIN1, PI3K classes, and tubulin isotypes)
# retain their own display groups. Architecture and confidence stay in the data.
FAMILY_PREFIXES = {
    'Integrin α': ('integrin alpha', 'integrin α'),
    'Integrin β': ('integrin beta', 'integrin β'),
    'Kindlin': ('kindlin family', 'kindlin like', 'kindlin candidate'),
    'Parvin': ('parvin family', 'parvin related', 'parvin like', 'parvin candidate'),
    'Talin': ('talin family', 'talin like'),
    'Vinculin': ('vinculin family', 'vinculin like'),
    'ILK': ('integrin linked kinase ilk', 'ilk pseudokinase'),
    'PINCH': ('pinch family', 'pinch like'),
    'Paxillin': ('leupaxin paxillin like', 'paxillin family', 'paxillin like'),
    'FAK': ('fak ptk2 family', 'fak family', 'fak like'),
    'Src': ('src family kinase', 'src family non receptor tyrosine kinase'),
    'Ena/VASP': ('ena vasp family', 'ena vasp like'),
    'Tensin': ('tensin family', 'tensin related', 'ptb sh2 tensin related',
               'long form ptb sh2 tensin related'),
    'Grb2': ('grb2 family',),
    'Testin': ('testin limpetin related', 'testin related', 'testin family'),
    'abLIM': ('ablim family',),
    'α-Actinin': ('alpha actinin family', 'α actinin family'),
    'Actin': ('actin conventional',),
    'ERM/NF2': ('erm nf2 family',),
    'Cortactin': ('cortactin hs1 like', 'hs1 cortactin repeat'),
    'ADF/Cofilin': ('adf cofilin family',),
    'Twinfilin': ('twinfilin family',),
    'Palladin/Myotilin': ('palladin myotilin family',),
    'ROCK': ('rock family',),
    'Trio/Kalirin': ('trio kalirin family', 'trio kalirin like'),
    'SOS-like': ('sos like dual',),
    'PIX': ('pix family rhogef',),
    'Class I PI3K': ('class i pi3k',),
    'Class II PI3K': ('class ii pi3k',),
    'PIK3R/p85': ('pik3r p85 like', 'c1 containing pik3r p85 like'),
    'AKT/PKB': ('akt pkb family',),
    'PKC': ('pkc like', 'novel protein kinase c family'),
    'PLC-β': ('phospholipase c beta family', 'phosphoinositide specific phospholipase c beta family'),
    'PRIP-like': ('prip plc like',),
    'Hemicentin': ('hemicentin family', 'hemicentin like'),
    'Collagen': ('collagen like extracellular matrix', 'collagen repeat protein',
                 'laminin g containing collagen like', 'type iv collagen like',
                 'vwc domain containing collagen like'),
    'ADAM': ('adam family metalloprotease', 'adam adamalysin family',
             'noncatalytic adam family', 'adam like metalloprotease'),
    'ADAMTS': ('compact adamts like', 'extended adamts like', 'adamts like'),
    'CIP4': ('cip4 family',),
    'Dynamin': ('classical dynamin family', 'dynamin family', 'dynamin related membrane remodelling'),
    'Calpain': ('c2 domain containing noncanonical calpain', 'calpain family',
                'calpain a b like', 'classical pef containing calpain', 'mit domain containing noncanonical calpain'),
    'KCNH': ('kcnh family voltage gated potassium channel', 'kcnh ether a go go family',
             'kcnh family potassium channel calpain fusion'),
    'CaMKII': ('camkii family',),
    'KLHL': ('klhl family btb back kelch', 'klhl1 like btb back kelch', 'klhl20 kleip like btb back kelch'),
    'MYLIP/IDOL': ('mylip idol family',),
    'FGFR': ('fgfr like receptor tyrosine kinase',),
    'ELMO/CED-12': ('elmo ced 12 family',),
    'EML': ('eml family microtubule associated protein',),
    'MAGI': ('magi family scaffold', 'magi like scaffold'),
    'LIN7': ('lin7 family',),
    'MAPK15/ERK8': ('mapk15 erk8 like',),
    'CDC14': ('cdc14 family', 'cdc14 like', 'cdc14 dsp'),
    'Ras-family GTPase': ('ras family small gtpase', 'ras like gtpase'),
    'Rab3': ('rab3 like small gtpase',),
    'Rab5': ('rab5 like small gtpase',),
    'ARF': ('arf family small gtpase',),
    'α-Tubulin': ('α tubulin', 'alpha tubulin'),
    'β-Tubulin': ('β tubulin', 'beta tubulin'),
    'γ-Tubulin': ('γ tubulin', 'gamma tubulin'),
    'ε-Tubulin': ('ε tubulin', 'epsilon tubulin'),
    'CapG': ('capg like three domain gelsolin', 'capg like three repeat gelsolin'),
    'Myosin II': ('class ii myosin heavy chain', 'class ii myosin tail rod protein'),
    'PKA': ('pka catalytic subunit like', 'pka prkx like catalytic kinase'),
}

EXACT_NAMES = {
    'ferm ph protein possible incomplete kindlin': 'Kindlin',
    'parvin family with clp': 'Parvin',
    'integrin linked kinase ilk pseudokinase family': 'ILK',
    'parvin related protein with n terminal clpp like region': 'Parvin',
}

_PREFIXES = {prefix: family for family, prefixes in FAMILY_PREFIXES.items() for prefix in prefixes}
_CANONICAL = {_key(family): family for family in FAMILY_PREFIXES}
_LEADING_VARIANT = re.compile(r'^(?:(?:extended incomplete|incomplete shortened|incomplete split|'
                              r'incomplete|truncated|partial)\s+)+')
_TRAILING_VARIANT = re.compile(r'\s+(?:possible fragment|possible truncated member|'
                               r'fragment|truncated|incomplete)$')


def common_family(label):
    """Group explicit architectural variants under a display-only parent name."""
    key = _key(label)
    if key in EXACT_NAMES:
        return EXACT_NAMES[key]
    # A qualifier such as 'incomplete/shortened' describes the architecture.
    key = _LEADING_VARIANT.sub('', key)
    if key in _CANONICAL:
        return _CANONICAL[key]
    return next((family for prefix, family in _PREFIXES.items()
                 if key == prefix or key.startswith(prefix + ' ')), label)


def catalogue_family_names(labels):
    """Also join a qualified label to an exact base label in the current library."""
    labels = list(dict.fromkeys(labels))
    by_key = {_key(label): label for label in labels}
    names = {label: common_family(label) for label in labels}
    for label in labels:
        if names[label] != label:
            continue
        base = _TRAILING_VARIANT.sub('', _LEADING_VARIANT.sub('', _key(label)))
        if base != _key(label) and base in by_key:
            names[label] = common_family(by_key[base])
    return names


# Explicit abbreviations for the longer curated sectors and common family names.
_COMPACT_NAMES = {_key(name): compact for name, compact in {
    'Cortactin / ADF-H–SH3': 'Cortactin/ADF-H',
    'Paxillin / PDZ scaffolds': 'Paxillin/PDZ',
    'Palladin / myotilin': 'Palladin/Myot.',
    'Arp2/3 components': 'Arp2/3',
    'Unconventional myosin': 'Unconv. myosin',
    'PP2A / PP4 / PP6': 'PP2A/PP4/PP6',
    'Calcineurin / PP5': 'Calcineurin/PP5',
    'Collagen-related': 'Collagen',
    'Multi-EGF scaffold': 'Multi-EGF',
    'Lectin / Ig / FN3': 'Lectin/Ig/FN3',
    'Ras-family GTPase': 'Ras GTPase',
    'Unresolved references': 'Unresolved refs',
    'Trematode references only': 'Trematode refs',
    'Broad bilaterian': 'Broad bilater.',
    'Narrower metazoan': 'Narrow metazoa',
    'ABI/Abl-interactor family': 'ABI',
    'AMP-activated protein kinase alpha family': 'AMPKα',
    "3',5'-cyclic-nucleotide phosphodiesterase family, subtype unresolved": 'Cyclic PDE',
}.items()}

PLOT_LABEL_LIMIT = 15


def short_family_label(label):
    """Compact a visible protein-family label without renaming the data record."""
    label = str(label)
    if len(label) <= PLOT_LABEL_LIMIT:
        return label
    family = common_family(label)
    if len(family) <= PLOT_LABEL_LIMIT:
        return family
    compact = _COMPACT_NAMES.get(_key(family))
    if compact:
        return compact

    # Named family descriptors often precede the architecture or function.
    # Keep explicit '-like'/'-related' qualifiers when they fit the label.
    name = re.sub(r'^(?:Incomplete|Truncated|Partial)\s+', '', family, flags=re.I)
    match = re.match(r'^(.+?)(?:[-‐‑– ]family\b|(?<=-like)\s|(?<=-related)\s)', name, flags=re.I)
    if match and len(match.group(1)) <= PLOT_LABEL_LIMIT:
        return match.group(1).rstrip(' -–')
    if len(name) <= PLOT_LABEL_LIMIT:
        return name
    prefix = name[:PLOT_LABEL_LIMIT - 1]
    return prefix.rstrip(' -–,/') + '…'


def plot_labels(names, families=None):
    """Return unique labels for a figure while keeping full names as keys."""
    families = families or {}
    names = sorted(set(names), key=lambda name: (len(name) > PLOT_LABEL_LIMIT, name.casefold(), name))
    result = {}
    used = set()
    for name in names:
        preferred = families.get(name, name) if len(name) > PLOT_LABEL_LIMIT else name
        base = short_family_label(preferred)
        label = base
        number = 2
        while label in used:
            suffix = f'·{number}'
            label = base[:PLOT_LABEL_LIMIT - len(suffix)].rstrip('… -–') + suffix
            number += 1
        result[name] = label
        used.add(label)
    return result
