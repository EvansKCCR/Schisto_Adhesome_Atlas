"""Read the curated orthogroup assessments and scope them to current candidates."""
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path

import pandas as pd

from atlas_paths import compressed_path, consensus_root
from library_refresh import CONSENSUS_EXPORTS, family_key


def consensus_paths(root):
    folder=consensus_root(root)
    paths=tuple(folder/CONSENSUS_EXPORTS[key] for key in ('nodes','edges'))
    compressed=tuple(path.with_suffix(path.suffix+'.gz') for path in paths)
    # The packaged audited pair takes precedence over uncompressed snapshots.
    if all(path.is_file() for path in compressed):
        return compressed
    return tuple(compressed_path(path) for path in paths)


def curated_available(root):
    paths=consensus_paths(root)
    present=[path.is_file() for path in paths]
    if any(present) and not all(present):raise ValueError('Both consensus node and edge libraries are required.')
    if not any(present):return False
    return 'candidate_evidence_json' in pd.read_csv(paths[0],sep='\t',nrows=0).columns


def consensus_signature(root):
    return tuple((str(p),p.stat().st_mtime_ns,p.stat().st_size) for p in consensus_paths(root) if p.is_file())


def _json(value):
    return json.loads(value)


def _join(values):
    return ' | '.join(sorted({str(v) for v in values if pd.notna(v) and str(v)}))


@lru_cache(maxsize=1)
def _read(signature):
    nodes,edges=(pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False) for path,_,_ in signature)
    for field in ('schema_version','source_contract_sha256'):
        if len((set(nodes[field])|set(edges[field]))-{''})!=1:
            raise ValueError(f'Curated node and edge libraries disagree on {field}.')
    if not nodes.identifier.is_unique or nodes.identifier.eq('').any():
        raise ValueError('Curated orthogroup IDs must be unique and present.')
    if nodes.node.ne(nodes.identifier).any():raise ValueError('Curated node aliases disagree with orthogroup IDs.')
    groups=set(nodes.identifier)
    if (set(edges.node1_string_id)|set(edges.node2_string_id))-groups or edges.node1_string_id.eq(edges.node2_string_id).any():
        raise ValueError('Curated edges must connect two existing orthogroups.')
    pairs=edges.apply(lambda row:tuple(sorted((row.node1_string_id,row.node2_string_id))),axis=1)
    if pairs.duplicated().any():raise ValueError('Curated edge library contains duplicate orthogroup pairs.')
    records={}; node_evidence={}
    for row in nodes.itertuples(index=False):
        evidence=_json(row.candidate_evidence_json)
        member_ids=set(row.member_ids.split(' | '))- {''}
        ids=[record['protein_id'] for record in evidence]
        if len(ids)!=len(set(ids)) or set(ids)!=member_ids or len(ids)!=int(row.member_count):
            raise ValueError(f'Candidate evidence and membership disagree for {row.identifier}.')
        for record in evidence:
            pid=record['protein_id']
            if pid in records:raise ValueError(f'Candidate is assigned to multiple curated orthogroups: {pid}')
            records[pid]=(row.identifier,record)
        node_evidence[row.identifier]=evidence
    pair_evidence=[]
    for row in edges.itertuples(index=False):
        if {row.endpoint_A_orthogroup,row.endpoint_B_orthogroup}!={row.node1_string_id,row.node2_string_id}:
            raise ValueError('Curated edge orientation disagrees with its orthogroups.')
        details=_json(row.species_pair_compatibility_json)
        seen=set()
        for pair in details:
            a,b=pair['candidate_A'],pair['candidate_B'];species=pair['species']
            key=(a,b,species)
            if key in seen:raise ValueError('Duplicate candidate pair in the curated assessment.')
            seen.add(key)
            for pid,og in ((a,row.endpoint_A_orthogroup),(b,row.endpoint_B_orthogroup)):
                if pid not in records or records[pid][0]!=og or records[pid][1]['Specie']!=species:
                    raise ValueError(f'Candidate pair {a} / {b} does not resolve to its reported orthogroups and species.')
        if (str(row.default_network_eligible).lower()=='true')!=any(p['default_network_eligible'] for p in details):
            raise ValueError('Curated edge eligibility disagrees with the candidate-pair assessments.')
        pair_evidence.append(details)
    return nodes,edges,records,node_evidence,pair_evidence


def load_curated_consensus(root):
    signature=consensus_signature(root)
    if len(signature)!=2:raise ValueError('Both curated consensus libraries are required.')
    return _read(signature)


def _text(value):
    return '' if pd.isna(value) else str(value).strip()


def _current_identity(record,member):
    if record['Specie']!=member['species'] or family_key(record['putative_audited_family'])!=family_key(member['family']):return False
    for field in ('Consolidated_architecture','Pfam_architecture','NCBI_CDD_architecture','length'):
        if field in member and field in record and _text(member[field])!=_text(record[field]):return False
    return True


def reconcile_consensus(root,nodes,members,*,include_all=False):
    """Use exact curated candidate pairs. New catalogue members remain unassessed."""
    source_nodes,source_edges,records,node_evidence,pair_evidence=load_curated_consensus(root)
    source_index=source_nodes.set_index('identifier')
    current=members.drop_duplicates('sequence_id').set_index('sequence_id').to_dict('index')
    valid={pid for pid,member in current.items() if pid in records and records[pid][0]==member['orthogroup']
           and _current_identity(records[pid][1],member)}
    members=members.copy()
    for target,source in (('consensus_compatibility','compatibility_status'),('consensus_family_identity','family_identity_status'),
                          ('consensus_reference_family','projected_reference_family'),('consensus_identity_reason','identity_reason')):
        values={pid:records[pid][1].get(source,'') for pid in valid}
        members[target]=members.sequence_id.map(values).fillna('UNASSESSED' if target=='consensus_compatibility' else '')
    current_species=members.groupby('orthogroup').species.agg(set).to_dict()
    node_fields=[c for c in source_nodes if c not in nodes and c!='identifier']
    rows=[]
    for row in nodes.to_dict('records'):
        og=row['identifier'];ids=set(row['member_ids'].split(' | '))- {''}
        original=source_index.loc[og].to_dict() if og in source_index.index else {}
        row.update({field:original.get(field,'') for field in node_fields})
        scoped=[dict(record,current_catalogue_match=record['protein_id'] in valid)
                for record in node_evidence.get(og,[]) if record['protein_id'] in ids]
        counts=Counter(record.get('compatibility_status','UNASSESSED') for record in scoped if record['current_catalogue_match'])
        counts['UNASSESSED']+=len(ids)-sum(counts.values())
        counts={key:value for key,value in counts.items() if value}
        row['candidate_evidence_json']=json.dumps(scoped,ensure_ascii=False,separators=(',',':'))
        row['candidate_compatibility_counts']=json.dumps(counts,sort_keys=True)
        row['source_orthogroup_compatibility_status']=original.get('orthogroup_compatibility_status','UNASSESSED')
        row['orthogroup_compatibility_status']=next(iter(counts)) if len(counts)==1 else 'MIXED ASSESSMENT'
        rows.append(row)
    scoped_nodes=pd.DataFrame(rows,columns=list(dict.fromkeys([*nodes.columns,*node_fields,'source_orthogroup_compatibility_status'])))
    edges=[]
    for row,details in zip(source_edges.to_dict('records'),pair_evidence):
        selected=[]
        for pair in details:
            a,b=pair['candidate_A'],pair['candidate_B']
            if a not in current or b not in current:continue
            if current[a]['orthogroup']!=row['endpoint_A_orthogroup'] or current[b]['orthogroup']!=row['endpoint_B_orthogroup']:continue
            if current[a]['species']!=pair['species'] or current[b]['species']!=pair['species']:continue
            matched=a in valid and b in valid
            eligible=bool(pair['default_network_eligible'] and matched)
            if eligible or include_all:
                selected.append(dict(pair,current_catalogue_match=matched,
                                     source_default_network_eligible=pair['default_network_eligible'],default_network_eligible=eligible))
        if not selected:continue
        a_first=row['endpoint_A_orthogroup']==row['node1_string_id']
        left='candidate_A' if a_first else 'candidate_B';right='candidate_B' if a_first else 'candidate_A'
        for label,field in (('source',left),('target',right)):
            ids={pair[field] for pair in selected}
            row[label+'_candidates']=_join(ids)
            row[label+'_protein_names']=_join(current[pid]['candidate_annotation'] for pid in ids)
            row[label+'_family']=_join(current[pid]['family'] for pid in ids)
        row['shared_species']=_join(p['species'] for p in selected)
        row['shared_species_count']=len(set(p['species'] for p in selected))
        for side,og in (('source',row['node1_string_id']),('target',row['node2_string_id'])):
            key='reference_'+side+'_candidates'
            row[key]=_join(pid for pid in row[key].split(' | ') if pid in current and current[pid]['orthogroup']==og)
        ref_species=[{current[pid]['species'] for pid in row['reference_'+side+'_candidates'].split(' | ') if pid in current} for side in ('source','target')]
        row['reference_shared_species']=_join(ref_species[0]&ref_species[1])
        orthogroup_species=current_species.get(row['node1_string_id'],set())&current_species.get(row['node2_string_id'],set())
        row['orthogroup_shared_species']=_join(orthogroup_species)
        row['orthogroup_shared_species_count']=len(orthogroup_species)
        row['compatible_species']=_join(p['species'] for p in selected if p['default_network_eligible'])
        row['default_network_eligible']=any(p['default_network_eligible'] for p in selected)
        row['compatibility_counts_json']=json.dumps(dict(Counter(p['status'] if p['current_catalogue_match'] else 'UNASSESSED_CURRENT_CATALOGUE' for p in selected)),sort_keys=True)
        row['species_pair_compatibility_json']=json.dumps(selected,ensure_ascii=False,separators=(',',':'))
        # Keep detailed requirement observations for the selected endpoints.
        by_endpoint={side:{p['candidate_'+side] for p in selected} for side in ('A','B')}
        observations=_json(row['candidate_requirement_observations_json'])
        for branch in observations.values():
            for side,ids in by_endpoint.items():
                if side in branch:branch[side]={pid:value for pid,value in branch[side].items() if pid in ids}
        row['candidate_requirement_observations_json']=json.dumps(observations,ensure_ascii=False,separators=(',',':'))
        edges.append(row)
    result=pd.DataFrame(edges,columns=source_edges.columns)
    for column in ('shared_species_count','reference_pairs','reference_rows','orthogroup_shared_species_count'):
        result[column]=pd.to_numeric(result[column],errors='coerce')
    scoped_nodes.attrs['curated_library']=True
    scoped_nodes.attrs['matching_candidate_records']=len(valid)
    scoped_nodes.attrs['unassessed_current_members']=len(current)-len(valid)
    return scoped_nodes,result,members


def compact_edges(edges):
    """Keep the exact pairs and core evidence in the interactive network payload."""
    result=edges.drop(columns=['candidate_requirement_observations_json','requirement_definitions_json',
                             'reference_relationships_json','source_contract_json'],errors='ignore').copy()
    if 'species_pair_compatibility_json' in result:
        fields=('candidate_A','candidate_B','species','status','default_network_eligible','current_catalogue_match')
        result['species_pair_compatibility_json']=result.species_pair_compatibility_json.map(
            lambda value:json.dumps([{field:p.get(field) for field in fields} for p in _json(value)],separators=(',',':')))
    return result
