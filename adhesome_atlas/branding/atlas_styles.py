"""Responsive scientific workspace, typography and reusable interface surfaces."""
import streamlit as st
from urllib.parse import quote
from design_system import TOKENS_CSS

APP_CSS = '''
html{scroll-behavior:smooth}
[data-testid="stAppViewContainer"]{background:var(--atlas-workspace);font-family:var(--atlas-font)}
[data-testid="stMainBlockContainer"],.block-container{max-width:none;padding:3.7rem 2rem 3rem;min-width:0}
[data-testid="stMain"] [data-testid="stVerticalBlock"]{gap:1rem;min-width:0}
[data-testid="stAppViewContainer"] p,[data-testid="stAppViewContainer"] li{color:var(--atlas-text);font-size:1rem;line-height:1.6}
h1,h2,h3{font-family:var(--atlas-font);letter-spacing:-.035em;color:var(--atlas-ink);font-weight:750;line-height:1.2}
h1{font-size:2.6rem}h2{font-size:1.8rem}h3{font-size:1.3rem}
[data-testid="stHeader"]{background:#fff;border-bottom:1px solid var(--atlas-line)}
[data-testid="stHeading"]{scroll-margin-top:65px}
[data-testid="stMetric"]{background:var(--atlas-surface);border:1px solid var(--atlas-line);border-top:2px solid var(--atlas-primary);border-radius:6px;padding:17px 20px;box-shadow:none}
[data-testid="stMetricValue"]{font-variant-numeric:tabular-nums;letter-spacing:-.05em;color:var(--atlas-deep);font-size:2.45rem;font-weight:750}
[data-testid="stMetricLabel"] p{color:var(--atlas-muted)!important;font-size:.9rem!important;font-weight:650}
[data-testid="stWidgetLabel"] p{font-size:.85rem!important;letter-spacing:.01em}
[data-testid="stWidgetLabel"] p{color:var(--atlas-ink)!important;font-size:.94rem!important;font-weight:650}
[data-baseweb="select"]>div,[data-baseweb="input"]>div{border-radius:5px!important;border-color:var(--atlas-field-line)!important;background:white;color:var(--atlas-ink)}
[data-baseweb="tag"]{background:var(--atlas-primary)!important;color:#fff!important}
[data-baseweb="tag"] span,[data-baseweb="tag"] svg{color:#fff!important}
[data-testid="stButton"] button,[data-testid="stDownloadButton"] button,[data-testid="stLinkButton"] a{border-radius:5px;min-height:40px;border:1px solid var(--atlas-primary);background:white;color:var(--atlas-deep);font-weight:650;box-shadow:none}
[data-testid="stButton"] button{background:var(--atlas-primary);color:#fff}
[data-testid="stButton"] button p,[data-testid="stDownloadButton"] button p{color:inherit}
[data-testid="stButton"] button:hover{background:var(--atlas-deep);color:#fff;border-color:var(--atlas-deep)}
[data-testid="stDownloadButton"] button:hover,[data-testid="stLinkButton"] a:hover{background:var(--atlas-tint);border-color:var(--atlas-accent);color:var(--atlas-deep)}
button:focus-visible,a:focus-visible,summary:focus-visible{outline:3px solid var(--atlas-focus)!important;outline-offset:3px}
[data-testid="stDataFrame"],[data-testid="stPlotlyChart"]{border:1px solid var(--atlas-line);border-radius:6px;background:#fff;overflow:hidden}
.st-key-weighted_blueprint_frame{overflow-x:auto;background:#fff;scrollbar-color:#8896a4 #fff;padding-bottom:4px}
.st-key-weighted_blueprint_frame [data-testid="stPlotlyChart"]{min-width:1320px}
[data-testid="stExpander"]{border-radius:5px;border:1px solid var(--atlas-line);background:#fff;overflow:hidden}
[data-testid="stExpander"] summary{padding:12px 15px}
[data-testid="stExpander"] summary p{font-size:.94rem;font-weight:650;color:var(--atlas-deep)}
[data-testid="stTabs"] [role="tablist"]{display:flex;flex-wrap:wrap;align-items:stretch;gap:8px;padding:7px;border:1px solid var(--atlas-line);border-radius:9px;background:var(--atlas-tint);overflow:visible}
[data-testid="stTabs"] [role="tab"]{display:flex;align-items:center;justify-content:center;gap:9px;min-width:0;min-height:46px;padding:9px 14px;border:1px solid var(--atlas-line);border-radius:6px;background:white;color:var(--atlas-deep);font-weight:700;text-align:center;white-space:normal;cursor:pointer;transition:background .15s,border-color .15s}
[data-testid="stTabs"] [role="tab"] p{margin:0;color:inherit;font-size:1rem;line-height:1.3;white-space:normal}
[data-testid="stTabs"] [role="tab"]:hover{background:var(--atlas-tint);border-color:var(--atlas-primary)}
[data-testid="stTabs"] [role="tab"][aria-selected="true"]{background:var(--atlas-primary);border-color:var(--atlas-primary);box-shadow:inset 0 -3px 0 var(--atlas-cyan);color:white}
[data-testid="stTabs"] [role="tab"][aria-selected="true"]:hover{background:var(--atlas-deep);border-color:var(--atlas-deep)}
[data-testid="stTabs"] [role="tab"]:focus{outline:2px solid var(--atlas-focus);outline-offset:2px}
[data-testid="stTabs"] :is([data-baseweb="tab-highlight"],[data-baseweb="tab-border"],[data-testid="stTabsScrollLeft"],[data-testid="stTabsScrollRight"]){display:none}
.st-key-research_explorers [role="tab"]{flex:1 1 12rem;min-height:54px}
@media(max-width:620px){[data-testid="stTabs"] [role="tab"]{flex:1 1 9rem;justify-content:flex-start;text-align:left}.st-key-research_explorers [role="tab"]{flex-basis:100%}}
[data-testid="stAlert"]{border-radius:12px;font-size:.95rem}
[data-testid="stCaptionContainer"],[data-testid="stCaptionContainer"] p{color:var(--atlas-muted)!important;font-size:.88rem!important;line-height:1.55;opacity:1}
[data-testid="stMarkdownContainer"] a{color:var(--atlas-primary);text-underline-offset:3px}
[data-testid="stMarkdownContainer"] a:hover{color:var(--atlas-violet)}
iframe{max-width:100%;border-radius:6px}
.atlas-section-heading{display:flex;justify-content:space-between;align-items:end;gap:12px;margin:4px 0}
.atlas-section-heading h2{font-size:1.5rem;margin:0 0 5px}
.atlas-section-heading p{font-size:.9rem!important;color:var(--atlas-muted)!important;margin:0}
.atlas-section-kicker{font-size:10px;text-transform:uppercase;letter-spacing:.16em;font-weight:750;color:var(--atlas-primary);margin-bottom:7px}
.atlas-live-label{font-size:11px;font-weight:650;color:var(--atlas-primary);border:1px solid var(--atlas-line);border-radius:30px;padding:6px 11px;background:var(--atlas-tint);white-space:nowrap}
.atlas-live-label:before{content:"";display:inline-block;height:6px;width:6px;background:var(--atlas-primary);border-radius:50%;margin-right:6px}
.research-intro{margin:16px 0 0;max-width:1150px}
.research-intro h2{font-size:1.85rem;margin:0 0 12px;padding:0!important}
.research-intro p{margin:0;font-size:.96rem!important}
.st-key-research_programme_grid [class*="st-key-research_programme_"]{background:#f8fafc;border-color:var(--atlas-line);border-radius:11px;padding:15px 17px;gap:.75rem!important;min-width:0}
.research-programme{display:flex;flex-direction:column;align-items:flex-start;gap:.5rem;min-height:10rem;overflow-wrap:break-word}
.research-programme-icon{display:block;width:30px;height:30px;flex:none;background:var(--atlas-primary);-webkit-mask:var(--programme-icon) center/contain no-repeat;mask:var(--programme-icon) center/contain no-repeat;margin-bottom:.2rem}
.research-programme h3{margin:0;padding:0!important;font-size:1.22rem;line-height:1.35;letter-spacing:-.015em;color:var(--atlas-ink)}
[data-testid="stAppViewContainer"] .research-programme p{margin:0;font-size:1rem;line-height:1.45}
[data-testid="stAppViewContainer"] .research-programme .research-programme-basis{color:var(--atlas-muted);font-size:.88rem;margin-top:auto}
.st-key-research_programme_grid [data-testid="stExpander"] summary{padding:9px 12px}
@media(max-width:640px){.research-programme{min-height:0}.st-key-research_programme_grid [class*="st-key-research_programme_"]{padding:13px 15px}}
.research-legend{display:flex;flex-wrap:wrap;gap:8px;margin:4px 0}
.research-tag{display:inline-block;border:1px solid transparent;border-radius:30px;padding:5px 9px;font-size:12px;font-weight:700;line-height:1.4}
.research-tag.supported{background:var(--atlas-a-bg);color:var(--atlas-a);border-color:#c5dfd2}
.research-tag.provisional{background:var(--atlas-c-bg);color:var(--atlas-c);border-color:#e9cad6}
.research-tag.unassigned{background:#e9eef0;color:#394e58;border-color:#cbd5da}
.research-tag.published{background:#edf0fb;color:#334a87;border-color:#d2dbf1}
.research-tag.proposed{background:#fff5dc;color:#795718;border-color:#e9d69d}
.research-grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:18px;margin:8px 0 14px;align-items:start}
.research-card{border:1px solid var(--atlas-line);border-top:3px solid var(--atlas-primary);border-radius:6px;padding:24px;background:#fff;box-shadow:none;min-width:0;transition:border-color .15s}
.research-card:hover{border-color:var(--atlas-primary)}
.research-card-kicker{font-size:10px;color:var(--atlas-muted);text-transform:uppercase;letter-spacing:.12em;font-weight:750;margin-bottom:9px}
.research-card h3{font-size:1.45rem;line-height:1.2;margin:0 0 18px;padding:0!important;min-height:3.5rem}
.research-metrics{display:flex;flex-wrap:wrap;gap:14px;border-bottom:1px solid var(--atlas-line);padding-bottom:16px;margin-bottom:14px}
.research-metric{flex:1;min-width:90px}
.research-metric strong{font-size:2.15rem;line-height:1;font-variant-numeric:tabular-nums;color:var(--atlas-deep);display:block;letter-spacing:-.04em}
.research-metric.provisional strong{color:var(--atlas-c)}
.research-metric.unassigned strong{color:#394e58}
.research-metric>span{font-size:13px;line-height:1.4;display:block;margin-top:6px;color:var(--atlas-muted);font-weight:650}
[data-testid="stAppViewContainer"] .research-objective{font-size:.92rem;font-weight:650;line-height:1.45;min-height:2.7rem;margin:0 0 12px}
.research-card-label{font-size:12px;color:#303833;text-transform:uppercase;letter-spacing:.035em;font-weight:700;margin:14px 0 7px}
.research-links{display:flex;flex-wrap:wrap;gap:6px 4px;align-items:center;font-size:12px;line-height:1.8;overflow-wrap:anywhere}
[data-testid="stMarkdownContainer"] .research-link{display:inline-block;border:1px solid var(--atlas-line);background:var(--atlas-tint);color:var(--atlas-primary);border-radius:6px;padding:3px 7px;font-size:12px;font-weight:650;text-decoration:none;overflow-wrap:anywhere;max-width:100%;line-height:1.6}
[data-testid="stMarkdownContainer"] .research-link:hover{border-color:var(--atlas-violet);color:var(--atlas-deep)}
.research-protein,.research-orthogroup{font-family:ui-monospace,Consolas,monospace}
.research-unavailable{font-size:11px;color:#8a4e16;background:#fff6e4;padding:3px 6px;border-radius:5px}
.research-next{border-left:2px solid var(--atlas-primary);padding:2px 0 2px 12px;margin:18px 0}
.research-next>span{font-size:12px;font-weight:700;text-transform:uppercase;letter-spacing:.035em;color:var(--atlas-deep)}
[data-testid="stAppViewContainer"] .research-next p{font-size:.88rem;margin:5px 0 0;line-height:1.55}
.research-card details{border-top:1px solid var(--atlas-line);padding-top:12px}
.research-card summary{cursor:pointer;font-size:12px;font-weight:750;color:var(--atlas-primary);padding:4px 0;list-style-position:inside}
.research-evidence{padding-top:12px}
[data-testid="stAppViewContainer"] .research-evidence p{font-size:.86rem;line-height:1.65;overflow-wrap:anywhere}
.research-difference{color:#8a4215!important;font-size:12px!important;font-weight:650}
.research-additional-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:14px}
.research-additional{padding:18px;background:#fff;border:1px solid var(--atlas-line);border-radius:6px;min-width:0}
.research-additional h4{font-size:1.1rem;margin:0 0 9px;padding:0!important;color:var(--atlas-deep)}
[data-testid="stAppViewContainer"] .research-additional p{font-size:.9rem;line-height:1.6;margin:10px 0}
.research-matrix{overflow-x:auto;border:1px solid var(--atlas-line);border-radius:12px;background:white}
.research-matrix table{width:100%;border-collapse:collapse;font-size:.92rem}
.research-matrix th,.research-matrix td{text-align:left;vertical-align:top;padding:16px 20px;border:0;border-bottom:1px solid var(--atlas-line);line-height:1.6}
.research-matrix thead th{background:var(--atlas-tint);color:var(--atlas-ink);font-weight:700;border-bottom:2px solid var(--atlas-accent)}
.research-matrix tbody th{width:22%;font-weight:700;background:#fff}
.research-matrix tr:last-child td,.research-matrix tr:last-child th{border-bottom:0}
.research-roadmap{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:14px;margin:12px 0}
.research-step{display:flex;align-items:start;gap:15px;padding:20px;background:white;border:1px solid var(--atlas-line);border-radius:6px;min-width:0}
.research-step-number{background:var(--atlas-primary);color:#fff;border-radius:50%;min-width:36px;height:36px;display:grid;place-items:center;font-size:13px;font-weight:700}
.research-step h4{font-size:1rem;line-height:1.7;margin:0;padding:0!important;overflow-wrap:anywhere}
.research-step .research-card-label{margin-top:0}
[data-testid="stAppViewContainer"] .research-step p{font-size:.9rem;line-height:1.6;margin:9px 0 12px}
@media(max-width:1250px){.research-grid{grid-template-columns:1fr}.research-card h3,.research-objective{min-height:0!important}.research-card{padding:22px}.research-metric{flex:0 1 160px}}
@media(max-width:760px){.research-additional-grid,.research-roadmap{grid-template-columns:1fr}.research-grid{gap:12px}.research-card{padding:18px}.research-matrix th,.research-matrix td{padding:12px;font-size:.85rem}.research-intro h2{font-size:1.5rem}}
@media(min-width:1600px){[data-testid="stMainBlockContainer"]{padding-inline:2.4rem}}
@media(max-width:1100px){[data-testid="stMainBlockContainer"],.block-container{padding:3.7rem 1.25rem 2rem}}
@media(max-width:760px){[data-testid="stMainBlockContainer"],.block-container{padding:3.7rem .85rem 2rem}.atlas-section-heading{align-items:start}.atlas-live-label{display:none}}
@media(prefers-reduced-motion:reduce){html{scroll-behavior:auto}*{transition:none!important}}
'''

PORTAL_CSS = '''
.st-key-atlas_portal_navigation,.st-key-atlas_portal_toolbar{box-sizing:border-box;padding:7px 12px;
  border:1px solid var(--atlas-line);background:#fff;border-radius:9px;gap:.5rem!important}
.st-key-atlas_portal_navigation [data-testid="stButton"] button{border-radius:5px;border-color:transparent;
  min-height:40px;padding:6px 11px;background:#fff;color:var(--atlas-deep);box-shadow:none}
.st-key-atlas_portal_navigation [data-testid="stButton"] button:hover{background:var(--atlas-tint);color:var(--atlas-deep)}
.st-key-atlas_portal_navigation [data-testid="stButton"] button[kind="primary"]{background:var(--atlas-tint);
  border-color:var(--atlas-line);border-bottom:3px solid var(--atlas-primary)}
.st-key-atlas_portal_navigation [data-testid="stButton"] button p{font-size:.91rem;font-weight:650}
.atlas-portal-brand{display:flex;align-items:center;gap:10px;padding:1px 14px 1px 0;color:var(--atlas-deep)}
.atlas-portal-brand>span{display:grid;place-items:center;width:36px;height:36px;border-radius:8px;
  background:var(--atlas-primary);color:#fff;font-weight:750;font-size:18px}
.atlas-portal-brand strong{font-size:1.15rem;letter-spacing:-.025em;white-space:nowrap}
.st-key-atlas_portal_toolbar{background:var(--atlas-tint)}
.st-key-atlas_portal_toolbar [data-testid="stTextInput"] input{min-height:38px;background:#fff}
.atlas-overview{padding:7px 0 0}
.atlas-overview h1{font-size:clamp(1.8rem,3vw,2.45rem);padding:0!important;margin:0 0 5px}
[data-testid="stAppViewContainer"] .atlas-overview>p{margin:0 0 15px;color:var(--atlas-muted)}
.atlas-overview-stats{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px;margin:0 0 15px}
.atlas-overview-stats>div{min-width:0;background:#fff;padding:12px 16px;border:1px solid var(--atlas-line);border-radius:7px}
.atlas-overview-stats strong{display:block;color:var(--atlas-deep);font-size:clamp(1.55rem,2.5vw,2rem);
  line-height:1.16;font-variant-numeric:tabular-nums}
.atlas-overview-stats span{display:block;margin-top:3px;color:var(--atlas-muted);font-size:.86rem;font-weight:650}
.atlas-overview-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:14px}
.atlas-workspace-card{min-width:0;background:#fff;border:1px solid var(--atlas-line);border-radius:9px;overflow:hidden}
.atlas-workspace-card>header{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;
  gap:6px 12px;padding:10px 15px;background:var(--atlas-tint);border-bottom:1px solid var(--atlas-line)}
.atlas-workspace-card h2{font-size:clamp(1.05rem,1.5vw,1.28rem);padding:0!important;margin:0;letter-spacing:-.02em}
[data-testid="stMarkdownContainer"] .atlas-portal-link{display:inline-block;color:var(--atlas-primary);
  font-size:.82rem;line-height:1.35;font-weight:700;text-decoration:none}
[data-testid="stMarkdownContainer"] .atlas-portal-link:hover{text-decoration:underline}
.atlas-workspace-content{min-width:0;padding:14px 15px}
[data-testid="stAppViewContainer"] .atlas-workspace-content p{font-size:.85rem;color:var(--atlas-muted);margin:5px 0 0}
.atlas-network-preview{display:block;width:100%;max-width:570px;height:auto;margin:auto}
.atlas-preview-edges path{fill:none;stroke:#6d8da6;stroke-width:1.65}
.atlas-preview-nodes rect{fill:#eff5fa;stroke:#7796ad;stroke-width:1.2}
.atlas-preview-nodes text{fill:#1b384f;text-anchor:middle;font-weight:650;font-size:15px;font-family:var(--atlas-font)}
.atlas-comparison{display:flex;gap:12px;align-items:center;min-height:197px}
.atlas-tree-mini{width:24%;flex:0 0 24%;min-width:0;text-align:center}
.atlas-tree-mini svg{display:block;width:100%;height:auto}
.atlas-tree-mini path{stroke:#53758f;stroke-width:1.15;fill:none}
.atlas-copy-mini{flex:1;min-width:0;overflow-x:auto}
.atlas-copy-mini table{width:100%;border:0;border-collapse:separate;border-spacing:3px;margin:0;
  font-size:.75rem;white-space:nowrap;font-variant-numeric:tabular-nums}
.atlas-copy-mini :is(th,td){border:0;padding:5px 3px;text-align:center;color:var(--atlas-deep)}
.atlas-copy-mini th:first-child{text-align:left;padding-left:0}
.atlas-copy-mini td{min-width:23px;border-radius:3px;font-weight:700}
.atlas-copy-mini .atlas-portal-link{font-size:.75rem}
.atlas-simulation-card{grid-column:1/-1}
.atlas-simulation-card .atlas-workspace-content{display:flex;align-items:center;gap:12px 22px;flex-wrap:wrap}
.atlas-clutch{display:flex;align-items:center;gap:7px;color:var(--atlas-muted);font-size:.85rem}
.atlas-clutch strong{padding:6px 10px;background:var(--atlas-tint);border:1px solid var(--atlas-line);border-radius:5px;color:var(--atlas-deep)}
@media(max-width:1020px){
  .atlas-overview-grid{grid-template-columns:minmax(0,1fr)}
}
@media(max-width:570px){
  .st-key-atlas_portal_navigation,.st-key-atlas_portal_toolbar{padding:6px 8px}
  .atlas-portal-brand{width:100%;min-height:36px}
  .atlas-overview-stats{grid-template-columns:repeat(2,minmax(0,1fr));gap:8px}
  .atlas-overview-stats>div,.atlas-workspace-card>header,.atlas-workspace-content{padding:9px}
  .atlas-comparison{flex-direction:column;align-items:stretch;min-height:0}
  .atlas-tree-mini{width:105px;flex:auto;align-self:center}
  .atlas-copy-mini :is(th,td){padding:4px 2px}
}
'''


def _icon_url(paths):
    svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" stroke="white" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round">'+paths+'</svg>'
    return f'url("data:image/svg+xml,{quote(svg)}")'


def explorer_icons_css():
    """Decorate native tab buttons without modifying their accessible labels."""
    icons={
        'target':'<circle cx="12" cy="12" r="9"/><circle cx="12" cy="12" r="5"/><path d="M12 12h.01"/>',
        'compare':'<rect x="3" y="5" width="18" height="14" rx="2"/><path d="M12 5v14M6 9h3m6 0h3M6 14h3m6 0h3"/>',
        'route':'<circle cx="5" cy="18" r="2"/><circle cx="12" cy="12" r="2"/><circle cx="19" cy="6" r="2"/><path d="m7 17 3.5-3.5m3-3 3.5-3.5"/>',
        'grid':'<path d="M4 4h6v6H4zm10 0h6v6h-6zM4 14h6v6H4zm10 0h6v6h-6z"/>',
        'domains':'<path d="M3 12h18"/><rect x="5" y="8" width="5" height="8" rx="1"/><rect x="13" y="7" width="6" height="10" rx="1"/>',
        'motif':'<circle cx="10" cy="10" r="6"/><path d="m14 14 6 6M7.5 10h5"/>',
        'layers':'<path d="m3 8 9-4 9 4-9 4zm0 4 9 4 9-4M3 16l9 4 9-4"/>',
        'tree':'<path d="M4 5v14m0-7h7m0-5v10m0-10h9m-9 10h9"/><circle cx="20" cy="7" r="1"/><circle cx="20" cy="17" r="1"/>',
        'sequence':'<path d="m8 5-6 7 6 7m8-14 6 7-6 7m-2-15-4 16"/>',
        'book':'<path d="M4 5h6c2 0 2 1 2 2v13c0-2-1-2-3-2H4zm16 0h-6c-2 0-2 1-2 2v13c0-2 1-2 3-2h5z"/>',
        'bars':'<path d="M4 5v15h16M8 16v-5m5 5V8m5 8V5"/>',
        'pin':'<path d="M18 10c0 4-6 9-6 9s-6-5-6-9a6 6 0 1 1 12 0z"/><circle cx="12" cy="10" r="2"/>',
        'list':'<rect x="5" y="3" width="14" height="18" rx="2"/><path d="M8 7h8M8 12h8m-8 5h5"/>',
        'members':'<circle cx="6" cy="7" r="2.5"/><circle cx="18" cy="7" r="2.5"/><circle cx="12" cy="18" r="2.5"/><path d="M8.5 7h7M7 9l4 7m6-7-4 7"/>',
        'pair':'<path d="M4 8h16m-4-4 4 4-4 4m4 4H4m4-4-4 4 4 4"/>',
        'actin':'<circle cx="5" cy="8" r="3"/><circle cx="12" cy="8" r="3"/><circle cx="19" cy="8" r="3"/><circle cx="8.5" cy="15" r="3"/><circle cx="15.5" cy="15" r="3"/>',
    }
    groups={
        'research_explorers':('target','compare','route'),
        'dossier_explorers':('grid','domains','motif','layers','tree','sequence','book'),
        'functional_explorers':('bars','tree','pin','layers'),
        'orthologue_explorers':('grid','list','members','pair'),
    }
    css=''
    for key,group in groups.items():
        for index,icon in enumerate(group,1):
            css+=f'.st-key-{key} [role="tablist"]>[role="tab"]:nth-child({index}){{--explorer-icon:{_icon_url(icons[icon])}}}\n'
        css+=f'''.st-key-{key} [role="tab"]::before{{content:"";flex:0 0 20px;width:20px;height:20px;background:currentColor;-webkit-mask:var(--explorer-icon) center/contain no-repeat;mask:var(--explorer-icon) center/contain no-repeat;pointer-events:none}}
'''
    for index, icon in enumerate(('target', 'pair', 'actin', 'layers', 'route'), 1):
        css += f'.st-key-research_programme_{index}{{--programme-icon:{_icon_url(icons[icon])}}}\n'
    return css


def apply_style():
    from scientific_text import install_streamlit,install_browser_typography
    install_streamlit()
    st.set_page_config(page_title='Schisto-Adhesome Atlas | Integrin–adhesome',page_icon='🧬',layout='wide',initial_sidebar_state='collapsed')
    st.markdown('<style>'+TOKENS_CSS+APP_CSS+PORTAL_CSS+explorer_icons_css()+'</style>',unsafe_allow_html=True)
    install_browser_typography()
