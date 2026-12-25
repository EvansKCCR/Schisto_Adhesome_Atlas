"""Spatial arrangement of the existing interactive family graph."""

LAYOUT_SCRIPT = r'''
const atlasModules = [
 {name:'Mechanical clutch', tone:'#397594', tint:'#edf5fa', roles:['Talin','Vinculin']},
 {name:'IPP scaffold', tone:'#237a6b', tint:'#e9f5f0', roles:['Kindlin','ILK','PINCH','Parvin']},
 {name:'Signalling', tone:'#966123', tint:'#fcf3e5', roles:['FAK','Src','Paxillin']},
 {name:'Actin regulation', tone:'#77518e', tint:'#f3edf8', roles:['α-Actinin','Zyxin','Ena/VASP']}
];
let atlasCoreView={w:1064,h:530};
const atlasCompactMap=canvas=>canvas.getBoundingClientRect().width<620;

function atlasModuleLayout(){
 const scene=document.getElementById('scene');
 if(!scene)return;
 const canvas=scene.ownerSVGElement;
 if(!canvas)return;
 const columns=atlasCompactMap(canvas)?2:4;
 const width=16+columns*262, actinY=462+(columns===2?314:0);
 atlasCoreView={w:width,h:actinY+68};
 canvas.setAttribute('preserveAspectRatio','xMidYMin meet');
 const groups=new Map([...scene.querySelectorAll('g[data-family]')].map(node=>[node.dataset.family,node]));
 const families=visibleFamilies.filter(f=>groups.has(f.id));
 const used=new Set(), positions=new Map();
 const background=svgEl('g',{'data-atlas-compartments':'','aria-hidden':'true','pointer-events':'none'});
 for(const item of [...scene.children])if(['rect','text'].includes(item.localName))item.remove();
 scene.insertBefore(background,scene.querySelector('path,g'));
 const rectangle=(x,y,width,height,fill,stroke='#dbe3e9',rx=12)=>background.append(
  svgEl('rect',{x,y,width,height,fill,stroke,rx}));
 const text=(value,x,y,options={})=>background.append(svgEl('text',{
  x,y,fill:'#172835','font-size':17,'font-weight':720,...options
 },value));
 function place(id,x,y,tone,tint){
  const group=groups.get(id);
  if(!group)return;
  const rect=group.querySelector('rect');
  const dx=x-Number(rect.getAttribute('x')),dy=y-Number(rect.getAttribute('y'));
  rect.setAttribute('x',x);rect.setAttribute('y',y);rect.setAttribute('stroke',tone);
  if(current.family!==id&&!nodeMatches(familyById[id]||{id,human_symbols:[]},settings()))rect.setAttribute('fill',tint);
  const dot=group.querySelector('circle');
  if(dot){dot.setAttribute('cx',Number(dot.getAttribute('cx'))+dx);dot.setAttribute('cy',Number(dot.getAttribute('cy'))+dy)}
  positions.set(id,{x,y,w:Number(rect.getAttribute('width')),h:Number(rect.getAttribute('height'))});
  used.add(id);
 }
 function placeRole(role,x,y,tone,tint){
  const members=families.filter(f=>!used.has(f.id)&&f.role===role);
  members.sort((a,b)=>Number(/partial|incomplete|truncated/i.test(a.label+' '+a.id))-
    Number(/partial|incomplete|truncated/i.test(b.label+' '+b.id))||b.supported_n-a.supported_n||a.id.localeCompare(b.id));
  if(members.length)place(members[0].id,x,y,tone,tint);
 }
 const centre=atlasCoreView.w/2;
 rectangle(16,46,width-32,79,'#e4eef3','#bdd4e0');
 text('Integrin αβ',centre,34,{'text-anchor':'middle','font-size':24});
 if(columns===4)text('Membrane',35,92,{'font-size':14,fill:'#405c70'});
 placeRole('Integrin α',centre-233,58,'#397594','#f8fcff');
 placeRole('Integrin β',centre+7,58,'#397594','#f8fcff');

 atlasModules.forEach((module,i)=>{
  const x=16+(i%columns)*262, y=145+Math.floor(i/columns)*314;
  rectangle(x,y,246,298,module.tint,module.tone);
  text(module.name,x+123,y+27,{'text-anchor':'middle'});
  module.roles.forEach((role,j)=>placeRole(role,x+10,y+40+j*62,module.tone,'#ffffff'));
 });

 rectangle(16,actinY,width-32,62,'#fcf6e8','#dec58d');
 for(let i=0;i<Math.floor((width-48)/27.8);i++){
  const x=31+i*27.8;
  if(x>centre-126&&x<centre+126)continue;
  background.append(svgEl('circle',{cx:x,cy:actinY+31+(i%2?8:-8),r:8,fill:'#e0c27e',stroke:'#b98a38'}));
 }
 placeRole('Actin',centre-113,actinY+4,'#997237','#fffdf7');
 if(!families.some(f=>f.role==='Actin'&&used.has(f.id)))text('Actin cytoskeleton',centre,actinY+37,{'text-anchor':'middle'});

 let y=actinY+99;
 const extras=families.filter(f=>!used.has(f.id));
 if(extras.length||groups.has('SmVKR1')){
  text('Additional families and variants',16,y);
  y+=18;
  const zones=[...new Set(extras.map(f=>f.zone))];
  if(groups.has('SmVKR1'))zones.push('Reproductive signalling');
  for(const zone of new Set(zones)){
   const ids=extras.filter(f=>f.zone===zone).sort((a,b)=>a.label.localeCompare(b.label)||a.id.localeCompare(b.id)).map(f=>f.id);
   if(zone==='Reproductive signalling'&&groups.has('SmVKR1'))ids.push('SmVKR1');
   const height=42+Math.ceil(ids.length/columns)*63;
   rectangle(16,y,width-32,height,'#f7fafc');text(zone,31,y+25,{'font-size':15});
   ids.forEach((id,i)=>place(id,26+(i%columns)*262,y+37+Math.floor(i/columns)*63,'#7898ad','#ffffff'));
   y+=height+14;
  }
 }
 extent={w:atlasCoreView.w,h:Math.max(atlasCoreView.h,y)};

 // Route the original edges between the relocated endpoints. Compartments
 // carry no graph links and never participate in path selection.
 const edges=new Map(activeEdges.map(edge=>[edge.id,edge]));
 for(const path of scene.querySelectorAll('path[data-edge-id]')){
  const edge=edges.get(path.dataset.edgeId),a=positions.get(edge?.a),b=positions.get(edge?.b);
  if(!a||!b)continue;
  const ax=a.x+a.w/2,ay=a.y+a.h/2,bx=b.x+b.w/2,by=b.y+b.h/2;
  if(Math.abs(ax-bx)<20){
   const bend=a.x+a.w+14;
   path.setAttribute('d',`M${ax+a.w/2} ${ay} C${bend} ${ay},${bend} ${by},${bx+b.w/2} ${by}`);
  }else{
   const mid=(ay+by)/2;
   path.setAttribute('d',`M${ax} ${ay} C${ax} ${mid},${bx} ${mid},${bx} ${by}`);
  }
 }
}
'''
