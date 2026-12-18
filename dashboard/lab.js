'use strict';
const $=id=>document.getElementById(id);
const node=(tag,text)=>{const el=document.createElement(tag); if(text!==undefined) el.textContent=text;return el};
const opt=(value,text)=>new Option(text,value);
const link=(text,url)=>{const a=node('a',text);a.href=url;return a};
const families={orders:'一次潮汐曲率・二次平均曲率',curvature:'TT波・干渉・測地線応答',brill:'Brill波の真空初期値',bulk_response:'材料応答・微小散乱',gw_power:'共振器・エネルギー変換',storage:'コンデンサーの捕捉・保持・放出',storage_scan:'コンデンサーの成立条件探索',resonance:'リング共振スペクトル',earth:'地球透過マップ',earth_tests:'地球の層・自転・位相',ranking:'イベント選別',observed:'実測strainの条件付き解析',population:'複数事象の感度予測',baseline:'v0.5の再現実験',field:'仮想装置の波動場',bench:'解析解・境界・格子の検査',compare:'装置と周波数の比較',structures:'複合構造・螺旋の探索',dispersion:'分散媒質の時間発展',guide:'導波・蓄積の逆算',clocks:'固有時間・物質振動',network:'時計配置・物質スケール'};
const groups={'Earth GW':['earth','earth_tests','ranking','observed','population','baseline'],'Wave Optics':['field','bench','compare','structures','dispersion','guide','resonance','storage','storage_scan'],'Relativity & Materials':['clocks','network','structures','orders','curvature','brill','bulk_response','gw_power']};
const choices={boundary:['sponge','wide_sponge','reflecting'],boundary_y:['periodic','hard','soft'],shape:['vacuum','slab','interface','prism','convex','fresnel','gradient','straight','curved','branch','cone','log_spiral','arch_spiral','ring'],law:['constant','inverse_square','lorentz','peters_sheet']};
const assumptions={earth:'球対称PREM・地表観測点・直線経路。横方向の不均質や実測屈折率を含むには独立な地球応答モデルが必要。',catalog:'公開イベントの推定量を使う。校正・天体波形・方向・背景雑音を含む検証が、観測上限の採択に必要。',wave:'複素スカラー波。x方向は離散放射境界、y方向は周期境界が標準で、波動場実験では反射壁も選択可能。開口への結合、材料の損失と実測応答が実機評価に必要。',rel:'指定した計量・線形応答とテスト時計。構成方程式、世界線、時計比較の雑音を実際の測定系に合わせる必要がある。'};
let lab,item,core='すべて',runList=[],csvRows=[],previewVersion=0,busy=false;
const escapeId=id=>encodeURIComponent(id);
function cores(){
 $('cores').replaceChildren(...['すべて',...Object.keys(groups)].map(k=>{const n=lab.items.filter(i=>k==='すべて'||i.core===k).length;let b=node('button',k+' '+n);b.setAttribute('aria-pressed',String(k===core));b.onclick=()=>{core=k;cores();list(true)};return b}));
}
function list(selectFirst=false){
 let q=$('search').value.toLowerCase();let rows=lab.items.filter(i=>(core==='すべて'||i.core===core)&&(i.id+i.title+i.status).toLowerCase().includes(q));
 $('listTitle').textContent='研究項目　'+rows.length+'件';
 $('items').replaceChildren(...rows.map(i=>{let b=node('button',i.id+'　'+i.title);b.dataset.id=i.id;b.setAttribute('aria-current',String(i.id===item?.id));b.onclick=()=>selectItem(i);return b}));
 if(selectFirst&&rows.length&&!rows.some(i=>i.id===item?.id))selectItem(rows[0]);
}
function selectItem(i){
 item=i;location.hash=i.id;list();$('location').textContent=i.core+'　/　'+i.id;$('title').textContent=i.title;
 $('tags').replaceChildren(...[/^[IL]/.test(i.id)?i.feasibility:'可能性 '+i.feasibility,i.status].map(x=>{let t=node('span',x);t.className='tag';return t}));
 $('formula').textContent=i.formula;
 let key=i.id[0]==='A'?'earth':i.id[0]==='B'?'catalog':i.core==='Wave Optics'?'wave':'rel';
 $('note').textContent=i.note; $('limits').textContent=i.id.startsWith('L')?'逆反応を含む時間発展、境界条件と観測者の指定が必要。L07・L08では関連する真空初期値を参照。':i.id.startsWith('I')?'実材料の複素応答と負荷・補機の測定が必要。各例の適用範囲と出典をPhase II報告に記載。':assumptions[key];
 $('refs').replaceChildren(link('計算コード','/source/'+i.kind),link('検証テスト','/tests'),...Object.entries(i.refs).map(([n,url])=>link(n,url)));
 let f=$('family');f.replaceChildren(...groups[i.core].map(k=>opt(k,families[k])));f.value=i.kind;parameters();
}
function parameters(){
 let kind=$('family').value;
 let defaults={...lab.defaults[kind],...(kind===item.kind?item.preset:{})};
 $('parameters').replaceChildren(...Object.entries(defaults).map(([k,v])=>{
 let lbl=node('label',k);let el=choices[k]?node('select'):node('input');
 if(choices[k])el.replaceChildren(...choices[k].map(n=>opt(n,n)));else{el.type='number';el.step='any';el.required=true}
 el.name=k;el.value=v;lbl.append(el);return lbl}));
 $('notice').textContent=busy?'実行中…':(kind!==item.kind||['L07','L08'].includes(item.id)||item.status==='未着手'?'関連モデルを表示中':'');
 refreshHistory();
}
function refreshHistory(){
 const k=$('family').value;
 runList=lab.runs.filter(r=>r.experiment===k&&r.outcome==='completed');
 const options=runList.map(r=>opt(r.id,r.utc.slice(0,19).replace('T',' ')+' UTC · '+r.id.slice(-6)+(r.inputs.shape?' · '+r.inputs.shape:'')));
 $('runs').replaceChildren(...options);$('other').replaceChildren(opt('','比較なし'),...options.map(o=>o.cloneNode(true)));
 if(item.preset.shape){let found=runList.find(r=>r.inputs.shape===item.preset.shape);if(found)$('runs').value=found.id;else $('runs').selectedIndex=-1}
 result();
}
const format=v=>typeof v==='number'?Number(v.toPrecision(7)).toString():v===undefined||v===null?'—':String(v);
function flatten(obj,prefix=''){let out={};for(const [k,v] of Object.entries(obj||{})){if(v&&typeof v==='object'&&!Array.isArray(v))Object.assign(out,flatten(v,prefix+k+'.'));else out[prefix+k]=v}return out}
function table(rows){let t=node('table');rows.forEach((r,i)=>{let tr=node('tr');r.forEach(v=>tr.append(node(i===0?'th':'td',v)));t.append(tr)});return t}
function result(){
 ++previewVersion;let r=runList.find(a=>a.id===$('runs').value),b=runList.find(a=>a.id===$('other').value);
 let box=$('result');box.replaceChildren();$('csvBox').hidden=true;if(!r){box.append(node('p','この条件の保存結果はまだありません。'));return}
 let m=flatten(r.metrics),n=flatten(b?.metrics);let rows=[['出力',r.id.slice(-6),...(b?[b.id.slice(-6)]:[])]];
 Object.keys(m).forEach(k=>rows.push([k,format(m[k]),...(b?[format(n[k])]:[])]));
 rows.push(['実行秒数',format(r.elapsed_s),...(b?[format(b.elapsed_s)]:[])]);box.append(table(rows));
 if(b){const inputRows=Object.keys(r.inputs).filter(k=>r.inputs[k]!==b.inputs[k]).map(k=>[k,format(r.inputs[k]),format(b.inputs[k])]);if(inputRows.length)box.append(table([['異なる入力','表示中','比較先'],...inputRows]))}
 const base='/artifact/'+r.id+'/';let links=node('div');for(const name of ['run.json',...r.artifacts])links.append(link(name,base+escapeId(name)));box.append(links);
 for(const name of r.artifacts.filter(x=>x.endsWith('.png'))){let img=node('img');img.src=base+name;img.alt=families[r.experiment]+' '+name;box.append(img)}
 let files=r.artifacts.filter(x=>x.endsWith('.csv'));if(files.length){$('csvBox').hidden=false;$('csv').replaceChildren(...files.map(x=>opt(x,x)));preview()}
}
async function preview(){
 let v=++previewVersion;const res=await fetch('/preview/'+$('runs').value+'/'+$('csv').value);if(!res.ok||v!==previewVersion)return;
 let data=await res.json();if(v!==previewVersion)return;csvRows=data.rows;if(!csvRows.length)return;
 let keys=Object.keys(csvRows[0]);let numeric=keys.filter(k=>csvRows.every(row=>row[k]!==''&&Number.isFinite(Number(row[k]))));
 $('x').replaceChildren(opt('','行番号'),...numeric.map(k=>opt(k,k)));$('y').replaceChildren(...numeric.map(k=>opt(k,k)));
 if(numeric.length>1){const varying=numeric.filter(k=>new Set(csvRows.map(r=>r[k])).size>1);$('x').value=keys[0]===numeric[0]&&varying.includes(numeric[0])?numeric[0]:'';$('y').value=keys.includes('aperture_flux_fraction')?'aperture_flux_fraction':(varying.find(k=>k!==$('x').value)||numeric[0])}
 $('preview').replaceChildren(node('small',data.total+'行（表は先頭の表示標本20件、グラフの抽出間隔 '+data.step+' 行）'),table([keys,...csvRows.slice(0,20).map(row=>keys.map(k=>row[k]))]));chart()
}
function chart(){
 let canvas=$('chart'),ctx=canvas.getContext('2d');ctx.clearRect(0,0,canvas.width,canvas.height);if(!$('y').value)return;
 let x=csvRows.map((r,i)=>$('x').value?+r[$('x').value]:i),y=csvRows.map(r=>+r[$('y').value]);let xl=Math.min(...x),xh=Math.max(...x),yl=Math.min(...y),yh=Math.max(...y);
 ctx.strokeStyle='#b6c7c9';ctx.strokeRect(85,15,565,157);ctx.strokeStyle='#176c66';ctx.beginPath();
 x.forEach((a,i)=>{let px=85+565*(a-xl)/(xh-xl||1),py=172-157*(y[i]-yl)/(yh-yl||1);if(i)ctx.lineTo(px,py);else ctx.moveTo(px,py)});ctx.stroke();ctx.fillStyle='#324956';ctx.font='12px system-ui';
 ctx.fillText(yh.toPrecision(4),4,22);ctx.fillText(yl.toPrecision(4),4,172);ctx.fillText(xl.toPrecision(4),85,192);ctx.fillText(xh.toPrecision(4),583,192);
}
$('run').onclick=async()=>{
 if(!$('parameters').reportValidity()||busy)return;
 const kind=$('family').value,inputs={};
 for(const e of $('parameters').elements){inputs[e.name]=e.type==='number'?Number(e.value):e.value}
 busy=true;$('run').disabled=true;$('notice').textContent='実行中…';
 try{let res=await fetch('/api/run',{method:'POST',headers:{'Content-Type':'application/json','X-GPH-Run':'1'},body:JSON.stringify({kind,inputs,research_id:item.id})});let doc=await res.json();if(!res.ok)throw Error(doc.error);
 lab.runs.unshift(doc);refreshHistory();if($('family').value===kind){$('runs').value=doc.id;result()}$('notice').textContent='保存しました　'+doc.elapsed_s.toFixed(2)+' 秒';
 }catch(e){$('notice').textContent=e.message}finally{busy=false;$('run').disabled=false}
};
$('search').oninput=()=>list(true);$('family').onchange=parameters;$('runs').onchange=result;$('other').onchange=result;$('csv').onchange=preview;$('x').onchange=$('y').onchange=chart;
fetch('/api/lab').then(r=>r.json()).then(d=>{lab=d;cores();selectItem(lab.items.find(i=>i.id===location.hash.slice(1))||lab.items.find(i=>i.id==='F01'))}).catch(e=>{$('title').textContent='読み込みに失敗しました。'+e.message});
