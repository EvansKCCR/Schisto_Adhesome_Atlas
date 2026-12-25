"""Link current candidate evidence profiles to the self-contained family map."""
from html import escape
from collections import defaultdict
import json
import re
import pandas as pd
from urllib.parse import urlencode,urlsplit,urlunsplit
from design_system import network_style
from literature import browser_evidence,browser_script
from data import CANDIDATE_FILE, CANDIDATE_SHEET, CDD_FILE, CDD_SHEET, DIRECT_FILE, TOPOLOGY_FILE
from hypothesis_layout import LAYOUT_SCRIPT
from motif_library import (CANDIDATE_FEATURE_FILE,CANDIDATE_FEATURE_SECTIONS,CATALYTIC_FIELDS,
                           SPECIFIC,VERIFIED_FIELDS,load_candidate_features,verified_profile_evidence)

PROFILE_FIELDS=['sequence_id','species','family','module','module_basis','candidate_annotation','grade','audit_classification',
 'assignment_confidence','family_support_level','family_decision','annotation_resolution',
 'protein_name_scope','length','orthogroup','orthology_scope','architecture','NCBI_CDD_architecture',
 'DeepLoc_2.1','DeepTMHMM','SignalP.v6.0','domain_score_0_4','orthology_raw_score_0_3',
 'orthology_score_0_3','motif_score_0_2','localization_score_0_1','total_score_0_10',
 'orthology_reference_species_count','Orthology_direct_reference_count','Orthology_reference_support',
 'Orthology_benchmark_status','Orthology_benchmark_weight','family_specific_CDD_support',
 'identity_rule','identity_competitors','alternative_family_hypotheses','equally_ranked_hypotheses','stage1_family_hypothesis',
 'annotation_notes','support_category','source','Review_status','Adhesome_tier','Primary_functional_branch',
 'Specific_module_or_role','Classification_confidence','Classification_basis','Taxonomic_class','Taxonomic_class_source','Orthogroup_taxonomic_class',
 'Schisto_literature_evidence_class','Schisto_literature_evidence_interpretation',
 'Schisto_literature_source_URLs']
DOMAIN_FIELDS=['accession','short_name','start','end','evalue','bitscore','interpretation']
MOTIF_FIELDS=['motif_function','start','end','representative_peptide','source_ELM_classes',
 'reassessed_context_tier','context_explanation','topology','overlapping_domains',
 'evaluation_status','evidence_scope','catalytic_signature_status','source']
ORTHOLOGY_FIELDS=['reference_species','orthologues','relationship','source_group_size','target_group_size']
START='<!-- ATLAS_CANDIDATE_PROFILES_START -->'
END='<!-- ATLAS_CANDIDATE_PROFILES_END -->'

# Remember the hit before SVG pointer capture retargets pointerup to the canvas.
# This repair is also applied when the atlas re-embeds an authored HTML snapshot.
_POINTER_HANDLERS=r'''let panning=null;
$('network').addEventListener('pointerdown',e=>{
 if(e.button!==0||panning)return;
 const family=e.target.closest('[data-family]'),edge=e.target.closest('[data-edge-id]');
 panning={pointerId:e.pointerId,clientX:e.clientX,clientY:e.clientY,x:zoom.x,y:zoom.y,moved:false,
  family:family?.getAttribute('data-family')||null,edge:edge?.getAttribute('data-edge-id')||null};
 $('network').setPointerCapture(e.pointerId);
});
$('network').addEventListener('pointermove',e=>{
 if(!panning||e.pointerId!==panning.pointerId)return;
 const dx=e.clientX-panning.clientX,dy=e.clientY-panning.clientY;
 panning.moved=panning.moved||Math.abs(dx)>5||Math.abs(dy)>5;
 if(!panning.moved)return;
 zoom.x=panning.x-dx*(zoom.w/$('network').getBoundingClientRect().width);
 zoom.y=panning.y-dy*(zoom.h/$('network').getBoundingClientRect().height);applyView();
});
$('network').addEventListener('pointerup',e=>{
 if(!panning||e.pointerId!==panning.pointerId)return;
 const hit=panning;panning=null;
 if($('network').hasPointerCapture(e.pointerId))$('network').releasePointerCapture(e.pointerId);
 if(hit.moved||Math.abs(e.clientX-hit.clientX)>5||Math.abs(e.clientY-hit.clientY)>5)return;
 if(hit.family)setNode(hit.family);else if(hit.edge)setEdge(hit.edge);
 else{current={family:null,edge:null};draw()}
});
for(const type of ['pointercancel','lostpointercapture'])$('network').addEventListener(type,e=>{
 if(panning?.pointerId===e.pointerId)panning=null;
});
'''

def _repair_pointer_selection(html):
    pattern=r"let panning=null;.*?(?=\$\('network'\)\.addEventListener\('wheel')"
    return re.sub(pattern,lambda _: _POINTER_HANDLERS,html,count=1,flags=re.S)

def atlas_url(base,view,protein):
    from navigation import HYPOTHESIS_PAGE
    if view=='Introduction' and protein:view=HYPOTHESIS_PAGE
    parts=urlsplit(base or '')
    return urlunsplit((parts.scheme,parts.netloc,parts.path,urlencode({'view':view,'protein':protein}),''))

def _records(frame,fields):
    return json.loads(frame.reindex(columns=fields).to_json(orient='values'))

def profile_payload(candidates,books=None,motifs=None,root=None,literature=None):
    """Keep exact IDs and original evidence; encode table headings only once."""
    candidates=candidates.drop_duplicates('sequence_id')
    ids=set(candidates.sequence_id)
    def grouped(frame,key,fields):
        columns=[key,*[field for field in fields if field in frame and field!=key]]
        selected=frame.loc[frame[key].isin(ids),columns]
        rows=defaultdict(list)
        for identifier,record in zip(selected[key],_records(selected,fields)):
            rows[str(identifier)].append(record)
        return {'fields':fields,'rows':dict(rows)}
    domains=books[CDD_FILE][CDD_SHEET].drop_duplicates(['sequence_id','accession','start','end']) if books is not None else None
    direct=books[DIRECT_FILE]['Direct_orthologues'].drop_duplicates() if books is not None else None
    library=None
    library_unavailable=False
    if root is not None:
        try:
            library=load_candidate_features(root)
        except (OSError,ValueError):
            library_unavailable=True
    curated=grouped(library,'candidate_id',list(library.columns)) if library is not None else None
    if curated is not None:
        curated['sections']=[{'tier':tier,'label':label} for tier,(label,_) in CANDIDATE_FEATURE_SECTIONS.items()]
    verified,catalytic=verified_profile_evidence(root,candidates,motifs) if root is not None and curated is None else (None,None)
    return {'fields':PROFILE_FIELDS,'candidates':_records(candidates,PROFILE_FIELDS),
      'literature':browser_evidence(literature,candidates),
      'domains':grouped(domains,'sequence_id',DOMAIN_FIELDS) if domains is not None else None,
      'motifs':grouped(motifs,'sequence_id',MOTIF_FIELDS) if motifs is not None else None,
      'curated_motif_catalytic':curated,'curated_motif_library_unavailable':library_unavailable,
      'verified_motifs':grouped(verified,'sequence_id',VERIFIED_FIELDS) if verified is not None else None,
      'catalytic_signatures':grouped(catalytic,'sequence_id',CATALYTIC_FIELDS) if catalytic is not None else None,
      'orthology':grouped(direct,'candidate_id',ORTHOLOGY_FIELDS) if direct is not None else None,
      'sources':{'candidates':CANDIDATE_FILE+' / '+CANDIDATE_SHEET,
       'domains':CDD_FILE,
       'motifs':SPECIFIC+' / context_filtered.tsv',
       **({'motif_catalytic_library':CANDIDATE_FEATURE_FILE} if curated is not None else {}),
       'orthology':DIRECT_FILE+' / Direct_orthologues',
       'topology':TOPOLOGY_FILE+' / Topology_predictions'}}

def strip_candidate_profiles(html):
    """Remove a prebuilt dossier payload before refreshing the map."""
    return re.sub(re.escape(START)+r'.*?'+re.escape(END),'',html,flags=re.S)


def candidate_map_html(html,payload,*,app_url='',focus_candidate='',connected_only=False):
    """Idempotent overlay; preserve the authored map's nodes and edge evidence."""
    html=strip_candidate_profiles(html)
    html=_repair_pointer_selection(html)
    config={'app_url':app_url,'focus_candidate':focus_candidate,'connected_only':connected_only}
    from scientific_text import owned_assets
    block=START+_STYLE+'<script>'+browser_script()+LAYOUT_SCRIPT+'</script>'+_SCRIPT.replace('__PROFILES__',json.dumps(payload,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<','\\u003c')).replace('__CONFIG__',json.dumps(config,ensure_ascii=False).replace('<','\\u003c'))+owned_assets()+END
    return html.replace('</body>',block+'</body>',1)

_STYLE=network_style()+r'''
<style>
.atlas-profiles-bar{padding:12px 20px;background:#fffbe6;color:#000;border-block:1px solid #d1b13b;display:flex;align-items:center;gap:10px;flex-wrap:wrap}
.atlas-profiles-bar input{flex:1;min-width:240px;padding:9px;font-size:15px;border:1px solid #08743f;border-radius:6px;color:#000;background:white}
.atlas-profiles-bar button,.atlas-profile button{padding:8px 12px;border:1px solid #064c2c;background:#fff;color:#000;border-radius:6px;cursor:pointer;font-weight:700}
.atlas-profile{padding:12px;margin:12px 0;border:2px solid #08743f;border-radius:10px;background:#fff;color:#000;font:14px Arial,sans-serif}
.atlas-profile h3,.atlas-profile p,.atlas-profile summary,.atlas-profile label{color:#000}.atlas-profile h3{margin:6px 0;font-size:18px}.atlas-profile summary{font-weight:700;cursor:pointer;padding:8px 0;font-size:15px}
.atlas-profile select,.atlas-profile input{width:100%;padding:8px;margin:5px 0;background:#fff;color:#000;border:1px solid #65776b;border-radius:5px;font-size:14px}
.atlas-profile .atlas-scroll{max-height:300px;overflow:auto;margin:6px 0}.atlas-profile table{border-collapse:collapse;width:100%;font-size:13px;color:#000}
.atlas-profile td,.atlas-profile th{border:1px solid #c4cfc5;padding:6px;text-align:left;vertical-align:top;overflow-wrap:anywhere}.atlas-profile th{background:#eef6ef;color:#000}.atlas-profile .atlas-actions{display:flex;gap:8px;flex-wrap:wrap;margin:12px 0}
.atlas-profile a{color:var(--atlas-primary);text-decoration:underline;font-weight:bold}.atlas-profile small{font-size:12px;color:#222}.atlas-profile button:focus-visible,.atlas-profile a:focus-visible{outline:3px solid var(--atlas-focus);outline-offset:2px}

.atlas-connected-info{padding:9px;background:#fff8ce;border:1px solid #c4a731;border-radius:6px;margin:8px 0;color:#000;font-size:14px}
.atlas-panel-close{display:none}
@media(min-width:760px){main{grid-template-columns:minmax(0,1fr) minmax(300px,370px)!important}.sidebar{position:sticky;top:12px;max-height:calc(100vh - 24px)!important;min-height:0!important;overflow:auto!important}#network{min-height:420px!important}}
@media(max-width:759px){.sidebar{position:fixed!important;right:0;top:0;width:min(94vw,430px);height:100vh;max-height:100vh!important;min-height:0!important;z-index:10000;box-shadow:-5px 0 24px #0005;transform:translateX(110%);transition:transform .16s ease}.atlas-side-open .sidebar{transform:translateX(0)}.atlas-panel-close{display:inline-block!important;margin-bottom:8px}.atlas-profiles-bar input{min-width:180px}}
</style>
<style>
header{padding:15px 20px}
header h1{font-size:21px;letter-spacing:-.03em}header p{font-size:12px}
main{padding:12px;gap:12px}.paper{border:1px solid var(--atlas-line);border-radius:14px;box-shadow:none}
.controlbar{padding:12px 16px;gap:12px;background:#fbfdfb;border:0;display:grid;grid-template-columns:repeat(3,minmax(0,1fr))}
.controlbar .ctrl{font-size:10px;letter-spacing:.07em;color:var(--atlas-muted)}.controlbar select,.controlbar input{width:100%;max-width:none}
.controlbar .toggles{grid-column:1/-1;padding:0}.controlbar .toggles label{font-size:13px}
.controlbar .toggles #atlas-connected-only{width:auto;accent-color:var(--atlas-primary)}
.atlas-connectivity-message{margin:0;padding:10px 16px;color:var(--atlas-deep);background:var(--atlas-tint);font-size:13px}
.atlas-profiles-bar{padding:11px 16px;gap:9px;background:#fff;border-color:var(--atlas-line);font-size:13px}
.atlas-profiles-bar label{color:var(--atlas-muted);font-weight:650}.atlas-profiles-bar input{min-width:180px;min-height:36px;font-size:14px;border-color:#bdcec5}
.atlas-profiles-bar button{background:var(--atlas-deep);color:#fff;border-color:var(--atlas-deep);font-size:13px}
.atlas-profiles-bar select{max-width:190px;padding:7px;font-size:13px}
#atlas-profile-status{width:100%;font-size:12px;color:var(--atlas-muted)}
.atlas-profiles-bar input[type=range]{flex:none;min-width:70px;width:80px;accent-color:var(--atlas-primary)}
.topstats{padding:9px 13px;gap:8px;border-color:var(--atlas-line)}.metric{background:#f1f6f3;padding:8px 11px;border-radius:9px;min-width:100px}
.metric span{font-size:11px;color:var(--atlas-muted)}.metric b{font-size:21px;letter-spacing:-.03em;color:var(--atlas-deep)}.metric small{font-size:10px;color:var(--atlas-muted)}
.graphheader{padding:11px 14px}.graphheader strong{font-size:14px}.graphheader .help{font-size:12px;line-height:1.5}
.btn{font-size:12px;min-height:32px;border-color:var(--atlas-line);border-radius:7px}.btn.major{background:var(--atlas-deep)}
#svgWrap{background:#fff;border-color:var(--atlas-line)}#network{height:clamp(520px,72vh,860px);background:white}
.legend{gap:11px;font-size:12px;line-height:1.5;color:var(--atlas-muted);padding:12px 14px}
.sidebar{padding:16px;background:#fff;border-color:var(--atlas-line)}.sidebar h2{font-size:20px;color:var(--atlas-deep);letter-spacing:-.03em}
.atlas-profile{border:0;border-radius:0;padding:0;margin:8px 0 20px;font:14px var(--atlas-font)}
.atlas-profile h3{font-size:18px;line-height:1.35;color:var(--atlas-deep)}.atlas-profile p{line-height:1.5}.atlas-profile label{font-size:12px;font-weight:700;color:var(--atlas-muted);display:block;margin-top:14px}
.atlas-profile select,.atlas-profile input{border:1px solid #c6d7cc;border-radius:8px;font-size:13px;padding:9px;margin:6px 0}
.atlas-profile select[size]{min-height:145px}.atlas-profile select option{padding:6px 8px}.atlas-profile select option:checked{background:var(--atlas-tint);color:var(--atlas-deep)}
.atlas-profile table{font-size:13px;line-height:1.5;border-collapse:collapse}.atlas-profile td,.atlas-profile th{border:0;border-bottom:1px solid var(--atlas-line);padding:9px 7px}.atlas-profile th{width:38%;font-weight:600}
.atlas-profile details{border-top:1px solid var(--atlas-line);margin-top:14px;padding-top:4px}.atlas-profile summary{font-size:14px;padding:12px 0;color:var(--atlas-deep)}
.atlas-profile .atlas-actions button{background:#eaf3ed;border:1px solid #c5dacc;border-radius:8px;font-size:12px;color:#173e2d}
.atlas-connected-info{background:#f1f6f2;border:0;border-left:3px solid #297652;border-radius:0 9px 9px 0;padding:12px;font-size:13px}
.atlas-connected-info p{margin:8px 0}.atlas-connected-info small{color:var(--atlas-muted);font-size:12px}
#atlas-family-counts{font-size:13px;color:var(--atlas-muted);padding-bottom:12px;border-bottom:1px solid var(--atlas-line)}
.atlas-filter-drawer{background:#fbfdfb;border-bottom:1px solid var(--atlas-line)}.atlas-filter-drawer>summary{font-size:13px;font-weight:650;color:var(--atlas-deep);padding:12px 16px;cursor:pointer;list-style-position:inside}
.atlas-evidence-drawer{background:white;border-top:1px solid var(--atlas-line)}.atlas-evidence-drawer>summary{padding:12px 16px;color:var(--atlas-deep);font-size:13px;font-weight:650;cursor:pointer}
@media(max-width:1000px){.atlas-profiles-bar select{max-width:155px}.controlbar{grid-template-columns:repeat(2,minmax(0,1fr))}.atlas-profiles-bar{padding:10px}.atlas-profiles-bar input{min-width:155px}}
</style>
'''

_SCRIPT=r'''
<script>
const atlasProfiles=__PROFILES__;
const atlasProfileConfig=__CONFIG__;
const atlasProfileIndex=new Map(atlasProfiles.candidates.map(values=>{const record=Object.fromEntries(atlasProfiles.fields.map((key,i)=>[key,values[i]]));return [record.sequence_id,record]}));
const atlasProfilesByFamily=new Map();
for(const record of atlasProfileIndex.values()){
 if(!atlasProfilesByFamily.has(record.family))atlasProfilesByFamily.set(record.family,[]);
 atlasProfilesByFamily.get(record.family).push(record);
}
let atlasCandidateId='';
let atlasLastContextKey='';
function atlasElement(tag,text,parent){const e=document.createElement(tag);if(text!==undefined)e.textContent=String(text??'');if(parent)parent.appendChild(e);return e}
function atlasPresent(value){return value!==null&&value!==undefined&&!['','[]','{}','nan','<na>','null'].includes(String(value).trim().toLowerCase())}
function atlasVisibleField(key){return !/(?:^|_)stage[_-]?1(?:_|$)|(?:^|_)(?:comments?|warnings?|notes?)(?:_|$)/i.test(key)}
function atlasTextValue(value){return atlasPresent(value)?String(value).replace(/^\s*(?:\[\s*(?:comment|warning)\s*\]\s*[:–-]?|(?:comment|warning)(?:\s+tag)?\s*:)\s*/i,''):''}
function atlasLabel(key){return ({sequence_id:'Protein accession',candidate_annotation:'Protein annotation',architecture:'Pfam architecture',orthogroup:'Orthogroup',orthology_scope:'Evolutionary scope','DeepLoc_2.1':'Localization',DeepTMHMM:'Transmembrane topology','SignalP.v6.0':'Signal peptide',total_score_0_10:'Integrated evidence score (0–10)',domain_score_0_4:'Domain score (0–4)',orthology_score_0_3:'Benchmark-adjusted orthology score (0–3)',motif_score_0_2:'Motif score (0–2)',localization_score_0_1:'Localization score (0–1)'})[key]||key.replaceAll('_',' ')}
function atlasKeyValues(parent,record,fields){const visible=fields.filter(key=>atlasVisibleField(key)&&atlasPresent(record[key]));if(!visible.length)return;const table=atlasElement('table',undefined,parent);for(const key of visible){const row=atlasElement('tr',undefined,table);atlasElement('th',atlasLabel(key),row);atlasElement('td',atlasTextValue(record[key]),row)}}
function atlasEvidenceTable(parent,section,id,title){if(!section)return;const details=atlasElement('details',undefined,parent);const rows=section.rows[id]||[];atlasElement('summary',title+' ('+rows.length+')',details);
 if(!rows.length){atlasElement('p','No additional information present in the current library. To be updated when additional information is available.',details);return}
 const scroller=atlasElement('div',undefined,details);scroller.className='atlas-scroll';const table=atlasElement('table',undefined,scroller),head=atlasElement('tr',undefined,table);
 const columns=section.fields.map((key,index)=>({key,index})).filter(({key,index})=>atlasVisibleField(key)&&rows.some(record=>atlasPresent(record[index])));
 columns.forEach(({key})=>atlasElement('th',atlasLabel(key),head));for(const record of rows){const tr=atlasElement('tr',undefined,table);columns.forEach(({index})=>atlasElement('td',atlasTextValue(record[index]),tr))}
}
function atlasLocusEvidence(parent,section,id,title,fields){
 if(!section)return;
 const entries=section.rows[id]||[],details=atlasElement('details',undefined,parent);
 details.open=entries.length>0;atlasElement('summary',title+' ('+entries.length+')',details);
 if(!entries.length){atlasElement('p','No context-verified records for this candidate in the current library.',details);return}
 for(const values of entries){
  const record=Object.fromEntries(section.fields.map((field,index)=>[field,values[index]]));
  const item=atlasElement('section',undefined,details);
  atlasElement('h4',record.feature||record.rule_id,item);
  if(atlasPresent(record.start)&&atlasPresent(record.end))record.position=record.start+'–'+record.end;
  atlasKeyValues(item,record,fields);
 }
}
function atlasCuratedMotifEvidence(parent,id){
 const library=atlasProfiles.curated_motif_catalytic;
 if(!library)return;
 const entries=(library.rows[id]||[]).map(values=>Object.fromEntries(library.fields.map((field,i)=>[field,values[i]])));
 atlasElement('h3','Candidate motif and catalytic library',parent);
 if(!entries.length){atlasElement('p','No curated motif or catalytic records are available for this candidate.',parent);return}
 for(const {tier,label} of library.sections){
  const hits=entries.filter(record=>record.evidence_tier===tier);
  if(!hits.length)continue;
  const details=atlasElement('details',undefined,parent);
  details.open=tier!=='Context-matched, provisional';
  atlasElement('summary',label+' ('+hits.length+')',details);
  for(const record of hits){
   const item=atlasElement('section',undefined,details);
   atlasElement('h4',record.motif,item);
   record.position=record.start_aa+'–'+record.end_aa;
   atlasKeyValues(item,record,['rule_id','evidence_type','motif_sequence','position','motif_context',
    'domain_context','ordered_signature_set','probable_function','interpretation_limit','evidence_source']);
   if(/^https?:\/\//i.test(record.literature_url||'')){
    const link=atlasElement('a','Supporting literature ↗',item);
    link.href=record.literature_url;link.target='_blank';link.rel='noopener noreferrer';
   }
  }
 }
}
function atlasDossierURL(id){if(!atlasProfileConfig.app_url)return '';const u=new URL(atlasProfileConfig.app_url);u.search='';u.hash='';u.searchParams.set('view','Protein dossier');u.searchParams.set('protein',id);return u.href}
function atlasLiterature(record){
 const evidence=atlasProfiles.literature||{},direct=evidence.protein_links?.[record.sequence_id]||[];
 const ids=new Set(direct.map(link=>link.reference_id));
 return [...direct,...(evidence.family_links?.[record.family]||[]).filter(link=>!ids.has(link.reference_id))];
}
function atlasCandidateEvidence(id){const record=atlasProfileIndex.get(id);if(!record)return null;
 const rows=section=>section&&(section.rows[id]||[]).map(values=>Object.fromEntries(section.fields.map((field,index)=>[field,values[index]])));
 const links=atlasLiterature(record),references=Object.fromEntries(links.map(link=>[link.reference_id,atlasProfiles.literature.references[link.reference_id]]));
 return {candidate:record,domains:rows(atlasProfiles.domains),motifs:rows(atlasProfiles.motifs),curated_motif_catalytic:rows(atlasProfiles.curated_motif_catalytic),verified_motifs:rows(atlasProfiles.verified_motifs),catalytic_signatures:rows(atlasProfiles.catalytic_signatures),orthologues:rows(atlasProfiles.orthology),sources:atlasProfiles.sources,literature:{links,references}};
}
function atlasProfileDownload(id){const profile=atlasCandidateEvidence(id);if(!profile)return;
 const blob=new Blob([JSON.stringify(profile,null,2)],{type:'application/json'}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=id+'_candidate_profile.json';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)
}
function atlasRenderProfile(parent,id){parent.replaceChildren();const record=atlasProfileIndex.get(id);if(!record)return;
 const heading=atlasElement('div',undefined,parent);heading.className='atlas-profile-heading';atlasElement('small','Candidate evidence dossier',heading);const grade=atlasElement('span','Grade '+record.grade,heading);grade.className='atlas-grade';grade.setAttribute('data-grade',record.grade);
 atlasElement('h3',record.candidate_annotation,parent);const accession=atlasElement('p',record.sequence_id+' · '+record.species,parent);accession.className='atlas-profile-id';
 const actions=atlasElement('div',undefined,parent);actions.className='atlas-actions';const url=atlasDossierURL(id);
 if(url){const link=atlasElement('a','Open complete Protein dossier ↗',actions);link.href=url;link.target='_blank';link.rel='noopener'}
 const button=atlasElement('button','Download candidate profile · JSON',actions);button.setAttribute('data-atlas-profile-download','true');button.onclick=()=>atlasProfileDownload(id);
 atlasKeyValues(parent,record,['family','module','Adhesome_tier','Primary_functional_branch','Specific_module_or_role','Classification_confidence','Classification_basis','grade','audit_classification','family_support_level','assignment_confidence','Review_status','family_decision','annotation_resolution','length','orthogroup','orthology_scope','Taxonomic_class','Taxonomic_class_source','Orthogroup_taxonomic_class']);
 const links=atlasLiterature(record);
 if(links.length){
  const studies=atlasElement('details',undefined,parent);
  atlasElement('summary','Literature and biological evidence ('+links.length+')',studies);
  renderLiteratureEvidence(studies,links,atlasProfiles.literature.references);
 }
 const architecture=atlasElement('details',undefined,parent);architecture.open=true;atlasElement('summary','Architecture & localization',architecture);atlasKeyValues(architecture,record,['architecture','NCBI_CDD_architecture','DeepLoc_2.1','DeepTMHMM','SignalP.v6.0']);
 const evidence=atlasElement('details',undefined,parent);atlasElement('summary','Integrated evidence & family decision',evidence);atlasKeyValues(evidence,record,['total_score_0_10','domain_score_0_4','orthology_raw_score_0_3','orthology_score_0_3','motif_score_0_2','localization_score_0_1','Orthology_benchmark_status','Orthology_benchmark_weight','Orthology_reference_support','identity_rule','identity_competitors','alternative_family_hypotheses','equally_ranked_hypotheses']);
 if(atlasProfiles.curated_motif_catalytic)atlasCuratedMotifEvidence(parent,id);
 else {
  if(atlasProfiles.curated_motif_library_unavailable)atlasElement('p','The candidate motif and catalytic library is currently unavailable.',parent);
  atlasLocusEvidence(parent,atlasProfiles.verified_motifs,id,'Context-verified functional motifs',['rule_id','position','residues','context','source']);
  atlasLocusEvidence(parent,atlasProfiles.catalytic_signatures,id,'Domain-verified catalytic signatures',['rule_id','domain','signatures','context_status','source']);
 }
 atlasEvidenceTable(parent,atlasProfiles.domains,id,'CDD domain hits');atlasEvidenceTable(parent,atlasProfiles.motifs,id,'Motif context evidence');atlasEvidenceTable(parent,atlasProfiles.orthology,id,'Reference orthologues');
 atlasElement('small','Profile sources: '+Object.values(atlasProfiles.sources).join(' · '),parent)
}
function atlasFamilyRecords(family){const o=settings();return (atlasProfilesByFamily.get(family)||[]).filter(p=>(o.species==='all'||p.species===o.species)&&(o.grade==='all'||o.grade==='AB'&&['A','B'].includes(p.grade)||p.grade===o.grade))}
function atlasGradeCounts(records){return Object.fromEntries(['A','B','C','D','Ungraded'].map(grade=>[grade,records.filter(p=>p.grade===grade).length]))}
function atlasFamilyProfiles(family){const panel=document.getElementById('sidebar');if(!panel)return;const records=atlasFamilyRecords(family),grades=atlasGradeCounts(records);
 const headings=[...panel.querySelectorAll('h3')],old=headings.find(h=>h.textContent==='Candidate protein accessions');if(old){while(old.nextSibling)old.nextSibling.remove();old.remove()}
 const partnerIds=[...new Set(activeEdges.filter(e=>e.a===family||e.b===family).map(e=>e.a===family?e.b:e.a))];
 if(partnerIds.length){const partners=atlasElement('div',undefined,panel);partners.className='atlas-profile';atlasElement('label','Explore a potential linked partner family',partners);const partner=atlasElement('select',undefined,partners);partner.setAttribute('aria-label','Linked partner families');atlasElement('option','Select a partner family',partner).value='';for(const id of partnerIds.sort())atlasElement('option',id,partner).value=id;partner.onchange=()=>{if(partner.value)setNode(partner.value)}}
 const section=atlasElement('section',undefined,panel);section.className='atlas-profile';atlasElement('h3','Explore candidate profiles ('+records.length+')',section);
const counts=atlasElement('p',records.length+' candidates · A = '+grades.A+' · B = '+grades.B+' · C = '+grades.C+' · D = '+grades.D+' (unassigned)'+(grades.Ungraded?' · Ungraded = '+grades.Ungraded:''),section);counts.id='atlas-family-counts';
 const pathInfo=atlasElement('div',undefined,section);pathInfo.id='atlas-connected-info';pathInfo.className='atlas-connected-info';section.prepend(pathInfo);
 panel.prepend(section);panel.scrollTop=0;
 const close=atlasElement('button','Close candidate panel',section);close.className='atlas-panel-close';close.onclick=()=>document.body.classList?.remove('atlas-side-open');section.prepend(close);
 panel.setAttribute('aria-label','Candidate profiles and connected network paths');document.body.classList?.add('atlas-side-open');
 if(!records.length){atlasCandidateId='';atlasElement('p','No candidate profiles are associated with '+family+' under the selected species and confidence filters. No additional information present in the current library.',section);atlasHighlightConnections();return}
 const label=atlasElement('label','Find a candidate in this family',section),search=atlasElement('input',undefined,section);search.type='search';search.placeholder='Accession, annotation or orthogroup';search.setAttribute('aria-label',label.textContent);
 const select=atlasElement('select',undefined,section);select.size=6;select.setAttribute('aria-label','Candidate profiles for '+family);
 const detail=atlasElement('div',undefined,section);detail.id='atlas-profile-detail';
 function refresh(){const query=search.value.trim().toLowerCase();select.replaceChildren();for(const p of records.filter(p=>[p.sequence_id,p.candidate_annotation,p.species,p.orthogroup].join(' ').toLowerCase().includes(query))){const option=atlasElement('option',p.sequence_id+' · '+p.species+' · '+p.grade,select);option.value=p.sequence_id}if(records.some(p=>p.sequence_id===atlasCandidateId)&&[...select.options].some(o=>o.value===atlasCandidateId))select.value=atlasCandidateId;else select.selectedIndex=-1}
 search.oninput=refresh;select.onchange=()=>setNode(family,select.value);refresh();
 if(!records.some(p=>p.sequence_id===atlasCandidateId))atlasCandidateId=[...records].sort((a,b)=>(a.grade||'Z').localeCompare(b.grade||'Z')||a.sequence_id.localeCompare(b.sequence_id))[0].sequence_id;
 select.value=atlasCandidateId;atlasRenderProfile(detail,atlasCandidateId);
 const caption=atlasElement('p','Showing '+atlasCandidateId+'. All '+records.length+' candidates are available in the list above.',section);caption.style.fontWeight='700';
 atlasHighlightConnections()
}

function atlasConnectedPath(start,edges,mode='component',target=''){
 const adjacency=new Map();for(const e of edges){if(!adjacency.has(e.a))adjacency.set(e.a,[]);if(!adjacency.has(e.b))adjacency.set(e.b,[]);adjacency.get(e.a).push({node:e.b,edge:e.id});adjacency.get(e.b).push({node:e.a,edge:e.id})}
 const distance=new Map([[start,0]]),parents=new Map(),queue=[start],limit=target||mode==='component'?Infinity:Number(mode);
 for(let i=0;i<queue.length;i++){const node=queue[i];if(distance.get(node)>=limit)continue;const links=[...(adjacency.get(node)||[])].sort((a,b)=>a.node.localeCompare(b.node)||String(a.edge).localeCompare(String(b.edge)));for(const link of links){if(distance.has(link.node))continue;distance.set(link.node,distance.get(node)+1);parents.set(link.node,{node,edge:link.edge});queue.push(link.node)}}
 if(target){if(!distance.has(target))return {nodes:new Set([start]),edges:new Set(),path:[],distance,unreachable:true};const path=[target],ids=new Set();let next=target;while(next!==start){const parent=parents.get(next);ids.add(parent.edge);next=parent.node;path.unshift(next)}return {nodes:new Set(path),edges:ids,path,distance,unreachable:false}}
 const nodes=new Set(distance.keys()),ids=new Set(edges.filter(e=>nodes.has(e.a)&&nodes.has(e.b)).map(e=>e.id));return {nodes,edges:ids,path:[],distance,unreachable:false}
}
window.atlasConnectedPath=atlasConnectedPath;
function atlasHighlightConnections(){if(!current.family)return;
 const mode=document.getElementById('atlas-path-scope')?.value||'component',target=document.getElementById('atlas-path-target')?.value||'';
 const result=atlasConnectedPath(current.family,activeEdges,mode,target);
 document.querySelectorAll('[data-edge-id]').forEach(path=>{const included=result.edges.has(path.getAttribute('data-edge-id'));path.setAttribute('opacity',included?'1':'.045');if(included){path.setAttribute('stroke','#08743f');path.setAttribute('stroke-width','3')}});
 document.querySelectorAll('[data-family]').forEach(group=>{const id=group.getAttribute('data-family');group.setAttribute('opacity',result.nodes.has(id)?'1':'.25');if(result.nodes.has(id)){const rect=group.querySelector('rect');if(rect){rect.setAttribute('stroke',id===current.family?'#b91c1c':'#08743f');rect.setAttribute('stroke-width',id===current.family?'4':'3')}}});
 const info=document.getElementById('atlas-connected-info');if(info){info.replaceChildren();atlasElement('strong','Connected path from '+current.family,info);
 atlasElement('p',result.unreachable?'Target '+target+' is not connected under the selected network filters.':!result.edges.size?'No recorded connections for '+current.family+' in the active topology.':target?result.path.join(' ↔ '):result.nodes.size+' families · '+result.edges.size+' relationships · '+(mode==='component'?'connected component':mode+'-step neighborhood'),info);
 atlasElement('small','Paths follow recorded, undirected family associations and active evidence filters; they do not assign a causal direction.',info)}
 const status=document.getElementById('atlas-profile-status');if(status)status.textContent=current.family+' · '+result.nodes.size+' connected families · candidate profiles open in the side panel';
 atlasPublishContext();
}

window.atlasCandidateContext=function(){if(!current.family)return null;
 const candidate=window.atlasSelectedCandidate?.(),mode=document.getElementById('atlas-path-scope')?.value||'component',target=document.getElementById('atlas-path-target')?.value||'';
 const highlighted=atlasConnectedPath(current.family,activeEdges,mode,target),filters=settings();
 return {node:current.family,title:current.family,candidate:candidate?.sequence_id||'',candidate_annotation:candidate?.candidate_annotation||'',orthogroup:candidate?.orthogroup||'',species:candidate?.species||filters.species,module:'all',
  profile:candidate?atlasCandidateEvidence(candidate.sequence_id):null,profile_html:document.getElementById('atlas-profile-detail')?.innerHTML||'',
  candidates:atlasFamilyRecords(current.family).map(p=>({id:p.sequence_id,annotation:p.candidate_annotation,species:p.species,grade:p.grade})),
  candidate_counts:atlasGradeCounts(atlasFamilyRecords(current.family)),
  highlighted_path:{root:current.family,mode,target,nodes:[...highlighted.nodes],edges:activeEdges.filter(e=>highlighted.edges.has(e.id)),route:highlighted.path,unreachable:highlighted.unreachable},network_filters:filters};
};
function atlasPublishContext(force=false){const context=window.atlasCandidateContext();if(!context){if(atlasLastContextKey||force){atlasLastContextKey='';window.dispatchEvent(new CustomEvent('atlas-candidate-context',{detail:{cleared:true}}))}return;}
 const key=JSON.stringify([context.node,context.candidate,context.highlighted_path.mode,context.highlighted_path.target,context.highlighted_path.nodes,context.highlighted_path.edges.map(e=>e.id),context.network_filters]);
 if(!force&&key===atlasLastContextKey)return;atlasLastContextKey=key;
 window.dispatchEvent(new CustomEvent('atlas-candidate-context',{detail:context}));
}
window.atlasPublishContext=atlasPublishContext;

const atlasFamilyLabels=new Map(DATA.families.map(f=>[f.id,f.label||f.id]));
const atlasOriginalMatch=nodeMatches;
nodeMatches=(family,options)=>atlasOriginalMatch(family,options)||!!(options.search&&atlasFamilyLabels.get(family.id)?.toLowerCase().includes(options.search));
function atlasActivateNodes(){document.querySelectorAll('[data-family]').forEach(group=>{const family=group.getAttribute('data-family');group.setAttribute('role','button');group.setAttribute('tabindex','0');group.setAttribute('aria-pressed',String(current.family===family));group.setAttribute('aria-label',family+': open linked candidates and connected paths');group.onkeydown=event=>{if(event.key==='Enter'||event.key===' '){event.preventDefault();setNode(family)}}});atlasFitNodeLabels()}
function atlasFitNodeLabels(){const size=Number(document.getElementById('atlas-node-font')?.value||15);
 document.querySelectorAll('[data-family]').forEach(group=>{const rect=group.querySelector('rect'),texts=group.querySelectorAll('text'),label=texts[0];if(!rect||!label)return;
 const x=Number(rect.getAttribute('x'))+Number(rect.getAttribute('width'))/2,y=Number(rect.getAttribute('y')),width=Number(rect.getAttribute('width'))-22;
 const id=group.getAttribute('data-family'),full=atlasFamilyLabels.get(id)||id;
 label.textContent=full;label.setAttribute('font-size',size);label.setAttribute('fill','#000000');
 label.setAttribute('text-anchor','middle');
 const lines=[];let line='';for(const token of full.match(/[^_\s]+[_\s]*/g)||[full]){label.textContent=line+token;if(line&&label.getComputedTextLength()>width){lines.push(line);line=token}else line+=token}if(line)lines.push(line);
 label.replaceChildren();lines.forEach((text,index)=>{const span=document.createElementNS(SVGNS,'tspan');span.setAttribute('x',x);span.setAttribute('y',y+(lines.length>1?13:22)+index*Math.min(16,size));span.textContent=text;label.appendChild(span)});
 if(texts[1]){texts[1].setAttribute('fill','#000000');texts[1].setAttribute('font-size','11');texts[1].setAttribute('text-anchor','middle');texts[1].setAttribute('x',x);texts[1].setAttribute('y',y+Number(rect.getAttribute('height'))-9)}
 })
}
const atlasPathDraw=draw;
let atlasReadingView=true;
function atlasReadLabels(){const canvas=document.getElementById('network');if(!canvas)return;const box=canvas.getBoundingClientRect();if(!box.width||!box.height)return;const height=atlasCoreView.w*box.height/box.width;zoom={x:0,y:0,w:atlasCoreView.w,h:atlasCompactMap(canvas)?height:Math.max(atlasCoreView.h,height)};applyView()}
draw=function(){const resetView=needsFit;atlasPathDraw();atlasModuleLayout();if(resetView){if(atlasReadingView)atlasReadLabels();else fitView()}
 if(!current.family&&!current.edge)document.body.classList?.remove('atlas-side-open');
 else {const panel=document.getElementById('sidebar');document.body.classList?.add('atlas-side-open');if(panel&&!panel.querySelector('button.atlas-panel-close')){const button=atlasElement('button','Close side panel');button.className='atlas-panel-close';button.onclick=()=>document.body.classList?.remove('atlas-side-open');panel.prepend(button)}}
 atlasActivateNodes();atlasHighlightConnections();if(!current.family)atlasPublishContext()};

const atlasProfileNodeDetails=nodeDetails;
nodeDetails=function(family){atlasProfileNodeDetails(family);atlasFamilyProfiles(family)};
const atlasOriginalEdgeDetails=edgeDetails;
edgeDetails=function(edge){
 const evidence=atlasProfiles.literature;
 if(!edge||!evidence||edge.kind==='human_reference_transfer')atlasOriginalEdgeDetails(edge);
 else {
  const panel=document.getElementById('sidebar');
  panel.replaceChildren();
  atlasElement('h2',edge.a+' ↔ '+edge.b,panel);
  atlasElement('p',edge.label,panel);
  atlasElement('p','Published loci in the current library · '+(edge.direct_candidate_ids||[]).join(' · '),panel);
 }
 if(!edge||!evidence)return;
 const panel=document.getElementById('sidebar');
 atlasElement('h3','Literature evidence',panel);
 atlasElement('p',[edge.interaction_id,edge.evidence_origin,edge.kind].filter(Boolean).join(' · ').replaceAll('_',' '),panel);
 renderLiteratureEvidence(panel,(edge.reference_ids||[]).map(reference_id=>({reference_id})),evidence.references);
};
window.atlasSelectedCandidate=()=>{const record=atlasProfileIndex.get(atlasCandidateId);return record&&current.family===record.family&&atlasFamilyRecords(record.family).some(p=>p.sequence_id===record.sequence_id)?record:null};
// One selection transaction for pointer, keyboard, partner and candidate controls.
function atlasSelectNode(family,candidateId=''){
 const records=atlasFamilyRecords(family),requested=candidateId||atlasCandidateId;
 atlasCandidateId=records.some(p=>p.sequence_id===requested)?requested:([ ...records ].sort((a,b)=>(a.grade||'Z').localeCompare(b.grade||'Z')||a.sequence_id.localeCompare(b.sequence_id))[0]?.sequence_id||'');
 current={family,edge:null};draw();return current.family===family;
}
setNode=atlasSelectNode;window.atlasSelectNode=atlasSelectNode;
window.atlasSelectCandidate=function(id,locate=true){const record=atlasProfileIndex.get(id);if(!record)return false;
 if(!DATA.families.some(f=>f.id===record.family)){document.getElementById('atlas-profile-status').textContent='Candidate family is not represented on this map: '+record.family;return false}
 if(locate){document.getElementById('species').value=record.species;document.getElementById('grade').value='all';document.getElementById('scope').value='all';document.getElementById('search').value=''}
 if(!setNode(record.family,id)){
  if(atlasConnectedOnly?.checked)atlasShowConnectivityMessage('This family has no displayed connections. Clear “Show connected nodes only” to locate it.');
  return false;
 }
 const search=document.getElementById('atlas-profile-search');if(search)search.value=id;
 document.getElementById('atlas-profile-status').textContent=record.sequence_id+' · '+record.family+' · '+record.orthogroup;
 if(locate){const element=[...document.querySelectorAll('[data-family]')].find(e=>e.getAttribute('data-family')===record.family);if(element&&typeof element.getBBox==='function'){const b=element.getBBox();zoom={x:Math.max(0,b.x-420),y:Math.max(0,b.y-240),w:1100,h:720};applyView()}}
 return true
};
const atlasBar=atlasElement('section');atlasBar.className='atlas-profiles-bar';
const atlasGlobalLabel=atlasElement('label','Locate a candidate',atlasBar);atlasGlobalLabel.htmlFor='atlas-profile-search';
const atlasGlobalSearch=atlasElement('input',undefined,atlasBar);atlasGlobalSearch.id='atlas-profile-search';atlasGlobalSearch.setAttribute('list','atlas-profile-options');atlasGlobalSearch.placeholder='Protein ID, annotation, family or orthogroup';
atlasGlobalSearch.setAttribute('aria-label','Locate a candidate by protein ID, annotation, family or orthogroup');
const atlasOptions=atlasElement('datalist',undefined,atlasBar);atlasOptions.id='atlas-profile-options';
atlasGlobalSearch.addEventListener('focus',()=>{
 const suggestions=document.createDocumentFragment();
 for(const p of atlasProfileIndex.values()){const option=atlasElement('option',undefined,suggestions);option.value=p.sequence_id;option.label=[p.candidate_annotation,p.species,p.family,p.orthogroup].join(' · ')}
 atlasOptions.append(suggestions);
},{once:true});
const atlasLocate=atlasElement('button','Locate protein',atlasBar);const atlasStatus=atlasElement('span','Select an identifier to highlight its family and open the candidate profile.',atlasBar);atlasStatus.id='atlas-profile-status';atlasStatus.setAttribute('role','status');
const atlasFontLabel=atlasElement('label','Node labels',atlasBar);atlasFontLabel.htmlFor='atlas-node-font';const atlasNodeFont=atlasElement('input',undefined,atlasBar);atlasNodeFont.type='range';atlasNodeFont.id='atlas-node-font';atlasNodeFont.min='12';atlasNodeFont.max='18';atlasNodeFont.value='15';atlasNodeFont.setAttribute('aria-label','Network node label size');atlasNodeFont.oninput=atlasFitNodeLabels;

const atlasPathLabel=atlasElement('label','Connected path',atlasBar);atlasPathLabel.htmlFor='atlas-path-scope';
const atlasPathScope=atlasElement('select',undefined,atlasBar);atlasPathScope.id='atlas-path-scope';
for(const [value,label] of [['1','Direct partners'],['2','2-step neighborhood'],['component','Connected component']]){const option=atlasElement('option',label,atlasPathScope);option.value=value}atlasPathScope.value='1';atlasPathScope.onchange=()=>draw();
const atlasPathTargetLabel=atlasElement('label','Shortest path to',atlasBar);atlasPathTargetLabel.htmlFor='atlas-path-target';
const atlasPathTarget=atlasElement('select',undefined,atlasBar);atlasPathTarget.id='atlas-path-target';atlasElement('option','Choose a target family (optional)',atlasPathTarget).value='';
for(const id of new Set([...DATA.families.map(f=>f.id),...(DATA.special||[]).flatMap(e=>[e.a,e.b])])){const option=atlasElement('option',id,atlasPathTarget);option.value=id}atlasPathTarget.onchange=()=>draw();

function atlasLocateFromSearch(){const query=atlasGlobalSearch.value.trim();if(atlasProfileIndex.has(query)){window.atlasSelectCandidate(query);return}
 const matches=[...atlasProfileIndex.values()].filter(p=>[p.sequence_id,p.candidate_annotation,p.species,p.family,p.orthogroup].join(' ').toLowerCase().includes(query.toLowerCase()));
 if(matches.length===1)window.atlasSelectCandidate(matches[0].sequence_id);else atlasStatus.textContent=matches.length+' matching candidates. Choose a protein accession from the suggestions.'}
const atlasHeader=document.querySelector('header');if(atlasHeader)atlasHeader.after(atlasBar);else document.body.prepend(atlasBar);
atlasLocate.onclick=atlasLocateFromSearch;atlasGlobalSearch.onchange=()=>{if(atlasProfileIndex.has(atlasGlobalSearch.value.trim()))atlasLocateFromSearch()};atlasGlobalSearch.addEventListener('keydown',e=>{if(e.key==='Enter'){e.preventDefault();atlasLocateFromSearch()}});
const atlasNetworkToggles=document.querySelector('.controlbar .toggles');
let atlasConnectedOnly,atlasConnectivityMessage;
function atlasShowConnectivityMessage(message){
 if(!atlasConnectivityMessage)return;
 atlasConnectivityMessage.textContent=message;
 atlasConnectivityMessage.hidden=!message;
}
if(atlasNetworkToggles&&typeof filteredData==='function'){
 const label=atlasElement('label',undefined,atlasNetworkToggles);
 atlasConnectedOnly=atlasElement('input',undefined,label);
 atlasConnectedOnly.type='checkbox';atlasConnectedOnly.id='atlas-connected-only';
 atlasConnectedOnly.checked=atlasProfileConfig.connected_only;
 label.append(' Show connected nodes only');
 atlasConnectivityMessage=atlasElement('p');atlasConnectivityMessage.className='atlas-connectivity-message';
 atlasConnectivityMessage.setAttribute('role','status');atlasConnectivityMessage.hidden=true;
 document.getElementById('svgWrap')?.before(atlasConnectivityMessage);
 const networkData=filteredData;
 filteredData=function(){
  const options=networkData();
  atlasShowConnectivityMessage('');
  if(!atlasConnectedOnly.checked)return options;
  const endpoints=new Set();
  for(const {a,b} of activeEdges){endpoints.add(a);endpoints.add(b)}
  visibleFamilies=visibleFamilies.filter(family=>endpoints.has(family.id));
  if(current.family&&!endpoints.has(current.family)){
   atlasCandidateId='';
   atlasStatus.textContent='Select a connected family to open its candidate profiles.';
  }
  if(!endpoints.size)atlasShowConnectivityMessage('No connections match the active filters.');
  return options;
 };
 atlasConnectedOnly.onchange=()=>{needsFit=true;draw()};
}
const atlasFitButton=document.getElementById('reset'),atlasToolButtons=document.querySelector('.toolbuttons');if(atlasFitButton&&atlasToolButtons){atlasFitButton.textContent='Fit all';atlasFitButton.onclick=()=>{atlasReadingView=false;fitView()};const read=atlasElement('button','Core modules',atlasToolButtons);read.className='btn';read.title='Focus on integrin αβ and the four adhesion modules. Drag to explore additional families.';read.onclick=()=>{atlasReadingView=true;atlasReadLabels()}}
function atlasResizeMap(){
 const canvas=document.getElementById('network');if(!canvas||!canvas.getBoundingClientRect().width)return;
 if(atlasCompactMap(canvas)!==(atlasCoreView.w<620)){needsFit=true;draw()}
 else if(atlasReadingView)atlasReadLabels();
}
const atlasCanvas=document.getElementById('network');
if(atlasCanvas&&typeof ResizeObserver==='function')new ResizeObserver(atlasResizeMap).observe(atlasCanvas);
else window.addEventListener('resize',atlasResizeMap);
needsFit=true;draw();
if(atlasProfileConfig.focus_candidate&&!window.atlasSelectCandidate(atlasProfileConfig.focus_candidate)&&atlasConnectedOnly?.checked){
 atlasConnectedOnly.checked=false;
 needsFit=true;
 window.atlasSelectCandidate(atlasProfileConfig.focus_candidate);
}
</script>
'''
