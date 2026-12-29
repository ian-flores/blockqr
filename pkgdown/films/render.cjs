// Offline only. A frame is drawn from the captured R values at time t.
// Set PREVIEW=1 to write a proof of each shot without running the encoder.
const {createCanvas} = require('@napi-rs/canvas')
const fs = require('node:fs')
const {spawn, execFileSync} = require('node:child_process')
const {once} = require('node:events')
const path = require('node:path')
const folder = process.argv[2], selected = process.argv.slice(3)
const out = 'pkgdown/assets/'
const fps = 24, width = 1920, height = 1080
const canvas = createCanvas(width,height), g = canvas.getContext('2d')
const ink = '#182c2d', muted = '#53605b', paper = '#fcf7eb', grid = '#d9d5c6'
const teal = '#006b69', red = '#ad3d23', aqua = '#83e1cb', amber = '#ffbb65'
const colors = [teal,red,'#405594','#96540a','#813f69','#4d722f']
const serif = '"Iowan Old Style", Georgia, serif', sans = '"Avenir Next", sans-serif'
const mono = 'Menlo, monospace'
const unit = x => Math.max(0,Math.min(1,x))
const ease = x => unit(x)**2 * (3 - 2*unit(x))
const lerp = (a,b,p) => a+(b-a)*p
const num = x => x.toLocaleString('en-US')
function rect(x,y,w,h,c) { g.fillStyle=c; g.fillRect(x,y,w,h) }
function dot(x,y,r,c) { g.beginPath(); g.arc(x,y,r,0,2*Math.PI); g.fillStyle=c; g.fill() }
function line(x,y,x2,y2,c,w=2,dash=[]) {
  g.beginPath(); g.setLineDash(dash); g.moveTo(x,y); g.lineTo(x2,y2)
  g.strokeStyle=c; g.lineWidth=w; g.stroke(); g.setLineDash([])
}
function label(str,x,y,size,col=ink,face=sans,align='left',weight=500,limit=1220-x) {
  g.font=weight+' '+size+'px '+face
  const len=g.measureText(String(str)).width
  const avail=align==='left'?limit:align==='right'?x:2*Math.min(x,1280-x)
  if (len>avail && avail>0) g.font=weight+' '+(size*avail/len)+'px '+face
  g.fillStyle=col; g.textAlign=align; g.fillText(String(str),x,y)
}
function show(alpha,draw) {
  if (alpha<=0) return
  g.save(); g.globalAlpha*=unit(alpha); draw(); g.restore()
}
function start(bg) {
  g.resetTransform(); g.scale(1.5,1.5); rect(0,0,1280,720,bg)
}
function frame(clip,i,t) {
  const b=clip.beats[i]
  start(paper)
  show(i?ease(t/.24):1,()=>label(b.title,60,81,55,ink,serif,'left',700))
  draw[clip.id](clip.data,i,t)
  // Keep the R prompt and result clear of the player's control strip.
  rect(0,482,1280,240,ink)
  label('>',55,550,41,amber,mono)
  label(b.command,110,550,40,paper,mono)
  show(ease((t-.4)/.24),()=>label(b.output||'>',55,613,39,b.output?aqua:amber,mono))
}
function axes(x,y,w,h,xt,yt) {
  for (const [p,v] of yt) {
    line(x,y-h*p,x+w,y-h*p,grid,2)
    label(v,x-18,y-h*p+10,27,muted,sans,'right')
  }
  line(x,y,x+w,y,ink)
  for (const [p,v] of xt) label(v,x+w*p,y+38,27,muted,sans,'center')
}
function matrix(d,x,y,size,tri,progress=1) {
  const n=d.length, w=size/n
  for(let r=0;r<n;r++) for(let c=0;c<n;c++) {
    if(c>=n*progress) continue
    const v=d[r][c]
    rect(x+w*c,y+w*r,w+.25,w+.25,r>c&&tri ? grid : r===c?ink:v>.2?red:v>.01?'#77aaa3':v<-.01?'#c6d9ca':'#a8c7be')
  }
}
function timeBar(name,v,max,y,c,p) {
  label(name,63,y+13,39,c,mono)
  const len=715*v/max
  rect(266,y-25,len*p,50,c)
  show(ease((p-.85)/.15),()=>label(v.toFixed(3)+' s',290+len,y+13,36,c,mono))
}
const draw={}
draw['blockqr-explainer']=(d,i,t)=>{
  const [slow,fast]=d.times
  if(i<2) {
    matrix(d.matrix,74,122,320,i===1,i?1:ease((t+.5)/2))
    const value=i===0?'1,000 columns':'499,500 pairs'
    label(value,471,254,78,i?red:teal,serif,'left',700)
    label(i?'Count each pair once.':'10,000 simulated rows',475,322,42)
    label('Every tenth column shown',476,415,30,muted)
  } else if(i<4) {
    label('Median of 3 runs  /  M1 Pro  /  OpenBLAS, one thread',65,158,32,muted)
    timeBar('cor(x)',slow,slow,241,red,i===2?ease(t/1.8):1)
    timeBar('bcor(x)',fast,slow,341,teal,i===3?ease(t/.75):0)
    show(i===3?ease((t-1)/.55):0,()=>label((slow/fast).toFixed(1)+' times as fast on this run',266,439,42,teal,serif,'left',700))
  } else {
    for (const [j,fn] of ['cor(x)','bcor(x)'].entries()) {
      const x=212+596*j
      matrix(j?d.other:d.matrix,x,130,258,false,1)
      label(fn,x+129,442,36,j?teal:red,mono,'center')
    }
    label(i===4?'?':'≈',640,300,110,teal,serif,'center')
    const a=i===4?192*ease(t/3):192
    for (const x of [212,808]) {
      g.lineWidth=5; g.strokeStyle=ink; g.strokeRect(x+a+2,130+a+2,61,61)
    }
  }
}
draw['film-blockqr']=(d,i,t)=>{
  const X=v=>99+(v-1)*146, Y=v=>407-(v-5)*9.2
  const fit=v=>d.beta[0]+v*d.beta[1]
  axes(99,407,730,276,[1,2,3,4,5,6].map(v=>[(v-1)/5,v]),[10,20,30].map(v=>[(v-5)/30,v]))
  label('mpg',59,142,27,muted)
  label('Weight (1,000 lb)',875,444,32,muted)
  d.x.forEach((x,j)=>dot(X(x),Y(d.y[j]),9*(i?1:ease((t-j*.035+.25)/.45)),teal))
  if(i>0) {
    const end=i===1?1+5*ease(t/1.55):6
    line(X(1),Y(fit(1)),X(end),Y(fit(end)),red,5)
  }
  if(i<3) {
    label(['mtcars','mpg ~ wt','class "lm"'][i],875,244,50,i?red:teal,mono)
    label(['32 observations','Fitted line','Try predict()'][i],875,302,34)
  } else {
    const p=i===3?ease(t/1.25):1
    line(X(3),407,X(3),lerp(407,Y(fit(3)),p),ink,3,[8,6])
    dot(X(3),Y(fit(3)),16*p,ink); dot(X(3),Y(fit(3)),9*p,amber)
    if(i===4) line(X(3)+20,Y(fit(3)),835,Y(fit(3)),ink,2,[8,6])
    label(i===3?'3,000 lb':'21.3 mpg',868,275,60,red,serif,'left',700)
  }
}
draw['film-benchmarks']=(d,i,t)=>{
  const x=v=>340+(Math.log10(v)+2)*188
  label('Seconds on one thread, log scale',62,150,31,muted)
  label('10,000 rows × 500 columns',1210,150,30,muted,sans,'right')
  for(const v of [.01,.1,1,10,100]) {
    line(x(v),187,x(v),394,grid)
    label(v,x(v),435,30,muted,mono,'center')
  }
  for(const [j,key] of ['arm','x86'].entries()) {
    if(j&&i<2) continue
    const [a,b]=d[key], y=237+116*j, p=(j?i===2:i===0)?ease(t/1.35):1
    label(j?'x86':'ARM',65,y+12,40)
    label(Math.round(a/b)+'×',292,y+13,43,ink,serif,'right',700)
    const left=lerp(x(a),x(b),p)
    line(left,y,x(a),y,muted,3)
    dot(x(a),y,13,red); dot(left,y,13,teal)
    show(ease((p-.75)/.25),()=>{label('bcor()',left,y-24,28,teal,mono,'center'); label('cor()',x(a),y-24,28,red,mono,'center')})
    if((i===3||i===4)&&t>.3) {
      const pos=i===3?x(a):left
      g.strokeStyle=i===3?red:teal; g.lineWidth=3
      g.beginPath();g.arc(pos,y,22*ease((t-.3)/.4),0,Math.PI*2);g.stroke()
    }
  }
}
draw['film-blas-openmp']=(_,i,t)=>{
  const tall=i!==2
  const p=i===0?0:ease(t/1.1)
  for(const [j,name] of ['OpenBLAS','OpenMP'].entries()) {
    if(j&&i<3) continue
    const y=212+j*182
    const on=!j&&tall
    const col=on?teal:red
    label(name,70,y,53,col,serif,'left',700)
    label(j?'Package loops':'Matrix products',72,y+51,32,muted)
    const end=390+385*((j&&i===4)||(!j&&i===3)?1:p)
    line(390,y,775,y,grid,4)
    line(390,y,end,y,col,5)
    dot(end,y,10,col)
    if(j||i) {
      label(j?'This build':tall?'500 columns':'10 columns',583,y-25,32,ink,sans,'center')
      show((j&&i===4)||(!j&&i===3)?1:p,()=>{
        label(j?'One thread':on?'Blocked QR':'Base R',824,y+11,48,col,serif,'left',700)
      })
    } else {
      label('Installed on this Mac',425,y-28,34)
      label('libopenblasp-r0.3.31.dylib',425,y+68,39,teal,mono)
      const reveal=ease((t-.35)/1.05)
      line(495,y+83,495+190*reveal,y+83,red,5)
    }
  }
  if(i===1||i===2) {
    label('100,000 rows',70,376,39)
    for(let j=0;j<(tall?50:1);j++) {
      rect(393+j*15,313,11,100,tall?teal:red)
    }
    label('Each stripe represents 10 columns',391,454,28,muted)
  }
}
function errPlot(d,t) {
  d.diff.forEach((row,r)=>row.forEach((v,c)=>{
    if (t<.045*c) return
    rect(95+15*c,134+15*r,14,14,'#e1dfd0')
    show(unit(v/1.45),()=>rect(95+15*c,134+15*r,14,14,red))
  }))
}
draw['film-compatibility']=(d,i,t)=>{
  if(i===1||i===2) {
    for(const [j,v] of [d.a,d.b].entries()) {
      if(j&&i===1) continue
      const y=236+143*j
      label(j?'bcor(x)':'cor(x)',66,y,39,j?teal:red,mono)
      g.font='500 48px '+mono
      const dx=g.measureText('0').width
      for(let k=0;k<v.length;k++) {
        const x=310+dx*k, diff=d.a[k]!==d.b[k]
        if(i===2&&diff) show(ease((t-.35)/.6),()=>rect(x,y-48,dx,63,amber))
        label(v[k],x,y,48,ink,mono)
      }
    }
    label('Row 1, column 2',64,142,31,muted)
  } else {
    errPlot(d,i===4?2:t)
    label(i===0?'400 entries':i===3?'Largest gap':'Within tolerance',466,218,52,ink,serif,'left',700)
    label(i===0?'Different last digits':i===3?Math.max(...d.diff.flat()).toFixed(2)+'e-16':'all.equal(a, b)',466,308,52,i===0?red:teal,i===4?mono:serif)
    label('Darker squares show larger differences.',466,415,32,muted)
  }
}
function judge(y,i,t) {
  // Stable two-way merges of the four adjacent pairs, then the two halves.
  const passes=[y,[2,4,1,3,5,7,6,8],[1,2,3,4,5,6,7,8]]
  const X=k=>117+149*k
  const progress=i<3?0:i>3?2:2*unit((t-.35)/4)
  const order=passes[progress>=1?1:0], next=passes[progress>=1?2:1]
  const p=ease(progress>=1?progress-1:progress)
  const positions=y.map(v=>lerp(order.indexOf(v),next.indexOf(v),p))
  if(i<3) {
    label('First judge',62,137,29,muted)
    label('Second judge',62,448,29,muted)
  } else label(i===3?'Merge adjacent runs':'Sorted ranks',63,145,34,muted)
  for(let j=0;j<8;j++) {
    const v=y[j], x=X(positions[j]), end=X(v-1), c=colors[(v-1)%6]
    const extend=i===0?ease((t-j*.12+.3)/1.7):1
    line(x,219,lerp(x,end,extend),lerp(219,342,extend),c,6)
    dot(x,219,8,c);dot(end,342,8,c)
    show(i<3||i>3?1:1-Math.sin(p*Math.PI),()=>label(i<3?j+1:v,x,198,41,ink,mono,'center'))
    label(v,end,398,41,c,mono,'center')
  }
  if(i===2) {
    let count=0
    for(let a=0;a<8;a++) for(let b=a+1;b<8;b++) if(y[a]>y[b]) {
      const u=(b-a)/(b-a+y[a]-y[b])
      const r=12*ease((t-count++*.45)/.28)
      dot(lerp(X(a),X(y[a]-1),u),219+123*u,r,ink)
      dot(lerp(X(a),X(y[a]-1),u),219+123*u,r*.64,amber)
    }
    label(Math.min(6,Math.ceil(t/.45))+' of 6 crossings',1215,448,32,red,sans,'right')
  }
  if(i>=3) label(i===3?'Count each crossing once':'22 agreements, 6 reversals',1215,448,32,teal,sans,'right')
}
draw['film-internals']=(d,i,t)=>judge(d.y,i,t)
draw['film-ex-correlation']=(d,i,t)=>{
  const X=v=>191+992*v/5000
  if(i<4) {
    const n=i<2?10:2
    for(let j=0;j<n;j++) {
      const y=135+j*(n===2?65:22)
      rect(X(0),y,992,n===2?32:15,grid)
      const start=X(d.first[j])
      rect(start,y,(X(5000)-start)*(i?1:ease((t-j*.055+.2)/1.55)),n===2?32:15,teal)
      if(n===2||j===0||j===9) label('Stock '+(j+1),170,y+20,26,muted,sans,'right')
    }
    if(i===0) {
      label('First trade for 10 of the 1,000 stocks',190,427,34,muted)
    } else if(i===1) {
      d.complete.forEach((day,k)=>{if(k/100<t)line(X(day),368,X(day),402,red,2)})
      label('129 days in common across all 1,000 stocks',190,453,33,red)
    } else {
      rect(X(d.first[1]),261,(X(5000)-X(d.first[1]))*(i===2?ease(t/1.2):1),21,red)
      label(num(d.shared)+' shared days',X(d.first[1]),340,43,red,serif,'left',700)
      label('Day 1',187,409,30,muted); label('Day 5,000',1180,409,30,muted,sans,'right')
      if(i===3) label('129 → '+num(d.shared),186,339,45,ink,mono)
    }
  } else {
    line(105,285,626,285,grid);line(365,126,365,439,grid)
    for(const [j,[x,y]] of d.pair.entries()) if(j<350*t) dot(365+x*3550,285-y*1950,4.5,teal)
    label('Stocks 1 and 2',697,208,44,ink,serif,'left',700)
    label('r = '+d.rho.toFixed(3),697,289,54,teal,mono)
    label('First 500 shared days shown',697,380,31,muted)
  }
}
function dendro(d,x,y,w,h,p,color,cover=false) {
  const X=a=>x+(a-1)*w/95, Y=v=>y-v*h/d.edges.at(-1)[4]
  const C=k=>!color?ink:(cover?[aqua,amber,'#f88a67','#f2ddaa','#74b5ca','#d9bfeb']:colors)[d.groups[Math.round(k)-1]-1]
  for(const [j,[a,b,l,r,v]] of d.edges.entries()) {
    if(j>p*d.edges.length) continue
    for(const [k,prev] of [[a,l],[b,r]]) {
      const c=C(k)
      if(prev<d.cut) line(X(k),Y(prev),X(k),Y(Math.min(v,d.cut)),c,cover?3:4)
      if(v>d.cut) line(X(k),Y(Math.max(prev,d.cut)),X(k),Y(v),cover?paper:ink,4)
    }
    line(X(a),Y(v),X(b),Y(v),v>d.cut?(cover?paper:ink):C(a),4)
  }
  if(color&&!cover) {
    line(x-22,Y(d.cut),x+w+22,Y(d.cut),red,3,[10,8])
    for(const key of new Set(d.groups)) {
      const center=X((d.groups.indexOf(key)+d.groups.lastIndexOf(key))/2+1)
      label(d.counts[key-1],center,y+54,38,colors[key-1],mono,'center')
    }
  }
}
draw['film-ex-clustering']=(d,i,t)=>{
  if(i===0) {
    d.x.forEach((row,r)=>row.forEach((v,c)=>{
      if(r<t*15+1) rect(65+c*12,137+r*12,10.8,10.8,v>.8?teal:v<-.8?red:v>0?'#92beb1':'#efc18e')
    }))
    label('24 rows',833,243,47,ink,serif,'left',700)
    label('60 features shown',833,311,34,muted)
  } else if(i<=2) {
    for(let r=0;r<25;r++) for(let c=0;c<r;c++) if(i===2||r<1+11*t)
      dot(95+c*12,126+r*12,5,c===0&&i===1?red:teal)
    label(i===1?'One dot per pair': '7,998,000 pairs',482,241,66,ink,serif,'left',700)
    label(i===1?'First 25 customers shown':'4,000 × 3,999 ÷ 2',485,325,42,teal)
    if(i===2) label('First 25 customers shown',484,412,30,muted)
  } else dendro(d,95,388,1090,253,i===3?ease(t/2.8):1,i===4)
}
draw['film-large-model']=(d,i,t)=>{
  if(i<2) {
    axes(121,402,621,251,[[0,1],[1,10]],[[0,20],[.4,40],[.8,60]])
    label('Sales',76,148,29,muted);label('Price',435,443,29,muted,sans,'center')
    d.price.forEach((v,j)=>{if(i||j<=t*435+1) dot(121+(v-1)*69,402-(d.sales[j]-20)*5,4.7,teal)})
    label(i?'325 columns':'300 stores',808,226,54,ink,serif,'left',700)
    label(i?'100,000 store-days':'Simulated sales',808,288,34,red)
    label('700 rows shown',808,399,30,muted)
  } else {
    const X=v=>198+(v+1.53)*17800
    line(X(-1.5),120,X(-1.5),404,muted,2,[8,7])
    d.slopes.forEach((v,j)=>{
      const y=144+40*j, c=j===0?red:teal
      label(['Fri','Mon','Sat','Sun','Thu','Tue','Wed'][j],150,y+10,30,c,sans,'right')
      line(197,y,1178,y,grid)
      const p=i===2?ease((t-.115*j)/1.35):1
      dot(lerp(X(-1.5),X(v),p),y,j===0?13:9,c)
      if(i===3&&j===0) label('−1.49',X(v)-22,y+10,31,red,mono,'right')
    })
    label('−1.53',198,452,30,muted,mono,'center')
    label('−1.50',X(-1.5),452,30,muted,mono,'center')
    label('−1.48',X(-1.48),452,30,muted,mono,'center')
    label('Price effect',317,452,28,muted)
  }
}
const covers={
  'blockqr-explainer':['Timing cor()','and bcor()','1,000 columns','#142f32'],
  'film-blockqr':['Predicting mpg','with blm()','mtcars','#24344a'],
  'film-benchmarks':['Where did','157× come from?','Benchmarks','#552d28'],
  'film-blas-openmp':['Checking BLAS','and OpenMP','R on macOS','#1d3640'],
  'film-compatibility':['The last few','decimal places','Comparing results','#50313b'],
  'film-internals':['Counting','crossings','Kendall’s tau','#202f47'],
  'film-ex-correlation':['Which days','can we keep?','Missing returns','#193e3a'],
  'film-ex-clustering':['Cutting a tree','into six groups','4,000 customers','#263649'],
  'film-large-model':['What does a','price rise cost?','300 stores','#4a2924']
}
function cover({id,data:d},duration) {
  const [one,two,tag,bg]=covers[id]
  start(bg)
  g.save()
  switch(id){
    case 'blockqr-explainer':
      g.translate(1018,345); g.rotate(-.21)
      for(let r=0;r<60;r++) for(let c=0;c<60;c++){
        const v=d.matrix[r][c]
        const tint=r===c?paper:v>.2?amber:v>.01?aqua:'#619896'
        show(r===c||v>.2?1:.36+unit((v+.02)*22)*.59,()=>rect((r-30)*10,(c-30)*10,8,8,tint))
      }
      break
    case 'film-blockqr':
    case 'film-large-model': {
      const car=!!d.x
      const x=car?d.x:d.price,y=car?d.y:d.sales
      for(let k=0;k<6;k++)line(758,115+k*85,1250,115+k*85,'#ffffff20')
      x.forEach((v,j)=>{
        const X=car?760+(v-1)*111:760+(v-1)*53,Y=car?560-(y[j]-8)*16:560-(y[j]-20)*10
        show(car?1:.7,()=>dot(X,Y,car?11:4.2,car?aqua:amber))
      })
      if(car) line(748,560-(d.beta[0]+.9*d.beta[1]-8)*16,1260,560-(d.beta[0]+5.5*d.beta[1]-8)*16,amber,6)
      else line(748,260,1260,406,paper,5)
      break
    }
    case 'film-internals':
      for(let k=0;k<8;k++){
        const y=118+61*k,end=118+61*(d.y[k]-1),c=[amber,aqua,paper,'#eb8469'][k%4]
        line(755,y,1190,end,c,5);dot(755,y,11,c);dot(1190,end,11,c)
      }
      break
    case 'film-ex-clustering':
      dendro(d,728,560,468,420,1,true,true)
      line(716,362,1224,362,amber,3,[10,8])
      break
    case 'film-compatibility':
      for(let i=0;i<7;i++){
        const s=(i%2?d.a:d.b).slice(-8)
        for(let j=0;j<8;j++)label(s[j],754+58*j,150+73*i,73,j>=5?(i%2?aqua:amber):'#b38a91',mono)
      }
      break
    case 'film-benchmarks':
      for(let i=0;i<=12;i++){
        const y=100+38*i
        line(780,y,1220,y,'#ffe9ce38')
      }
      for(const [i,v] of [d.arm[0],d.arm[1],d.x86[0],d.x86[1]].entries()){
        const x=788+i*113,h=440*v/d.arm[0]
        rect(x,556-h,81,h,i%2?aqua:amber)
        line(x,556-h,x+81,556-h,i%2?aqua:amber,5)
      }
      break
    case 'film-ex-correlation':
      for(const [j,start] of d.first.entries()){
        const y=120+j*48,x=742+start*.091
        line(742,y,1197,y,'#ffffff24',7)
        line(x,y,1197,y,j===1?amber:aqua,12)
        dot(x,y,13,j===1?amber:paper)
      }
      break
    case 'film-blas-openmp':
      for(let j=0;j<15;j++)for(let k=0;k<15;k++){
        const x=753+k*30,y=122+j*30
        if(k<7)rect(x,y,24,24,j>=7?amber:aqua)
        else line(x,y+12,x+24,y+12,j>=7?aqua:paper,5)
      }
  }
  g.restore()
  const size=Math.min(97,592/Math.max(...[one,two].map(s=>{
    g.font='700 100px '+serif; return g.measureText(s).width/100
  })))
  label(tag,76,156,36,aqua,mono)
  label(one,72,308,size,paper,serif,'left',700)
  label(two,72,316+size,size,paper,serif,'left',700)
  dot(114,541,42,paper)
  g.beginPath();g.moveTo(105,522);g.lineTo(105,560);g.lineTo(134,541);g.fillStyle=bg;g.fill()
  label('0:'+duration,187,554,41,paper,mono)
}
function stamp(t) {return '00:00:'+String(t).padStart(2,'0')+'.000'}
function captions(beats) {
  let t=0
  return 'WEBVTT\n\n'+beats.map(b=>{
    const start=t
    t+=b.seconds
    const words=b.note.split(' ')
    let index=1
    while(words.slice(0,index).join(' ').length<b.note.length/2-3)index++
    return stamp(start)+' --> '+stamp(t)+'\n'+words.slice(0,index).join(' ')+'\n'+words.slice(index).join(' ')+'\n'
  }).join('\n')
}
async function render(clip) {
  const {id,beats}=clip, base=out+id
  const length=beats.reduce((s,b)=>s+b.seconds,0)
  cover(clip,length)
  if(process.env.PREVIEW) {
    fs.writeFileSync(path.join(folder,id+'-0.jpg'),canvas.toBuffer('image/jpeg',94))
    beats.forEach((b,i)=>{
      frame(clip,i,b.seconds-.45)
      fs.writeFileSync(path.join(folder,id+'-'+(i+1)+'.jpg'),canvas.toBuffer('image/jpeg',94))
    })
    return
  }
  const poster = canvas.toBuffer('image/jpeg',90)
  // Reuse the mastered audio without re-encoding it. Render to a sibling file
  // so an interrupted run cannot erase the only copy of a soundtrack.
  const music = base+'.mp4', next = base+'.next.mp4'
  const audioSeconds = Number(execFileSync('ffprobe', ['-v','error','-select_streams','a:0',
    '-show_entries','stream=duration','-of','csv=p=0',music], { encoding:'utf8' }))
  if (!audioSeconds || Math.abs(audioSeconds-length)>.05) {
    throw Error('Expected '+length+' seconds of music in '+music)
  }
  const ff=spawn('ffmpeg',['-loglevel','error','-y','-f','rawvideo','-pix_fmt','rgba',
    '-s',width+'x'+height,'-r',String(fps),'-i','pipe:0','-i',music,
    '-map','0:v:0','-map','1:a:0','-c:a','copy','-c:v','libx264',
    '-pix_fmt','yuv420p','-crf','16','-preset','veryfast','-threads','4',
    '-g',String(2*fps),'-movflags','+faststart',next],{stdio:['pipe','ignore','inherit']})
  const done=once(ff,'close')
  for(const [i,b] of beats.entries()) {
    // Hold the composed image once all marks have settled.
    let buffer
    const stop=id==='film-internals'&&i===3?4.5:3
    for(let j=0;j<b.seconds*fps;j++) {
      if(j<=stop*fps) {
        frame(clip,i,j/fps)
        buffer=Buffer.from(canvas.data())
      }
      if(!ff.stdin.write(buffer)) await once(ff.stdin,'drain')
    }
  }
  ff.stdin.end()
  const [status]=await done
  if(status!==0)throw Error('Encoding failed for '+id)
  fs.renameSync(next,music)
  fs.writeFileSync(base+'.jpg',poster)
  fs.writeFileSync(base+'.vtt',captions(beats))
  console.log(id,length+' seconds',fs.statSync(base+'.mp4').size,'bytes')
}
async function main() {
  for(const id of selected.length?selected:Object.keys(covers)) {
    await render(JSON.parse(fs.readFileSync(path.join(folder,id+'.json'))))
  }
}
main().catch(e=>{console.error(e);process.exitCode=1})
