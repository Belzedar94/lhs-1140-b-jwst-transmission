/* Scientific plots use D3 7.9.0. All coordinates and series come from render_figures.py. */
const C = {
  bg:"#0b151e", panel:"#11202c", border:"#263c49", grid:"#314552", faint:"#8ca3b1",
  text:"#f1f5f4", sub:"#bacbd4", teal:"#66dfca", gold:"#ffc281", violet:"#beadff",
  sky:"#80c5ff", light:"#e7ecec", warm:"#eea8ac"
};
function txt(g,x,y,s,size=16,fill=C.text,weight=400,anchor="start") {
  return g.append("text").attr("x",x).attr("y",y).attr("font-size",size).attr("fill",fill)
    .attr("font-weight",weight).attr("text-anchor",anchor).text(s);
}
function rect(g,x,y,w,h,fill,stroke="none",radius=0) {
  return g.append("rect").attr("x",x).attr("y",y).attr("width",w).attr("height",h)
    .attr("rx",radius).attr("fill",fill).attr("stroke",stroke);
}
function rule(g,x1,y1,x2,y2,stroke,width=1,dash=null) {
  return g.append("line").attr("x1",x1).attr("y1",y1).attr("x2",x2).attr("y2",y2)
    .attr("stroke",stroke).attr("stroke-width",width).attr("stroke-dasharray",dash);
}
function point(g,x,y,c,r=3.5,square=false) {
  if(square) return rect(g,x-r,y-r,2*r,2*r,c);
  return g.append("circle").attr("cx",x).attr("cy",y).attr("r",r).attr("fill",c);
}
function line(g,xy,color,width,dash=null) {
  return g.append("path").attr("d",d3.line()(xy)).attr("fill","none").attr("stroke",color)
    .attr("stroke-width",width).attr("stroke-linejoin","round").attr("stroke-linecap","round").attr("stroke-dasharray",dash);
}
function create(w,h) {
  const s=d3.select("main").append("svg").attr("xmlns","http://www.w3.org/2000/svg")
    .attr("width",w).attr("height",h).attr("viewBox","0 0 "+w+" "+h)
    .attr("font-family","Arial, Helvetica, sans-serif").attr("role","img");
  rect(s,0,0,w,h,C.bg);
  return s;
}
function panel(s,x,y,id,title,sub) {
  const g=s.append("g").attr("transform","translate("+x+","+y+")");
  rect(g,0,0,752,389,C.panel,C.border,10);
  txt(g,22,38,id,17,C.teal,700);
  txt(g,52,39,title,24,C.text,600);
  txt(g,22,67,sub,15,C.sub);
  return g;
}
function axes(g,x,y,opt) {
  const left=x.range()[0],right=x.range()[1],base=y.range()[0],top=y.range()[1];
  for(const v of opt.yticks) {
    rule(g,left,y(v),right,y(v),C.grid,0.8);
    txt(g,left-9,y(v)+5,opt.yformat?opt.yformat(v):String(v).replace("-","−"),14,C.sub,400,"end");
  }
  rule(g,left,base,right,base,C.faint,0.8);
  for(const v of opt.xticks) {
    rule(g,x(v),base,x(v),base+5,C.faint);
    txt(g,x(v),base+21,opt.xformat?opt.xformat(v):String(v).replace("-","−"),14,C.sub,400,"middle");
  }
  if(opt.xlabel) txt(g,(left+right)/2,base+43,opt.xlabel,15,C.sub,500,"middle");
  if(opt.ylabel) txt(g,0,0,opt.ylabel,15,C.sub,500,"middle")
    .attr("transform","translate("+opt.ytitleX+","+((top+base)/2)+") rotate(-90)");
}
function errorbar(g,x,y,upper,lower,col,square=false,r=3.4) {
  rule(g,x,upper,x,lower,col,1.35);
  rule(g,x-2.8,upper,x+2.8,upper,col,1.1);
  rule(g,x-2.8,lower,x+2.8,lower,col,1.1);
  point(g,x,y,col,r,square);
}
const colors = [C.teal, C.gold];
const bandNames = ["CH₄  3.3 µm", "CO₂  4.3 µm"];
const signed = n => (n < 0 ? "−" : "+") + Math.abs(n).toFixed(1);
const dec = n => n.toFixed(1).replace("-", "−");
const count = d3.format(",d");
const visits = data.visits.length;

function spectralPlot(g, box, small) {
  const [left, top, right, bottom] = box;
  const x = d3.scaleLinear().domain([.5, 5.38]).range([left, right]);
  const extent = d3.extent(data.spectrum.flatMap(p => [p.relative_ppm-p.sigma_ppm, p.relative_ppm+p.sigma_ppm, 0]));
  const pad = (extent[1]-extent[0])*.06;
  const y = d3.scaleLinear().domain([extent[0]-pad,extent[1]+pad]).nice(5).range([bottom,top]);
  for (const [j,lo,hi,label] of [[0,3.10,3.55,"3.3 µm"],[1,4.08,4.52,"4.3 µm"]]) {
    rect(g,x(lo),top,x(hi)-x(lo),bottom-top,colors[j]).attr("opacity",.085);
    rule(g,x(lo),top,x(hi),top,colors[j],2.5);
    txt(g,x((lo+hi)/2),top-7,label,14,colors[j],600,"middle");
  }
  axes(g,x,y,{xticks:[1,2,3,4,5],yticks:y.ticks(5),xlabel:"Wavelength (µm)",
    ylabel:"Relative transit depth (ppm)",ytitleX:small?left-75:22});
  rule(g,left,y(0),right,y(0),C.faint,1.3,"5 5");
  for (const p of data.spectrum) {
    const color=p.wave>=3.1&&p.wave<3.55?colors[0]:p.wave>=4.08&&p.wave<4.52?colors[1]:C.sky;
    errorbar(g,x(p.wave),y(p.relative_ppm),y(p.relative_ppm+p.sigma_ppm),y(p.relative_ppm-p.sigma_ppm),color,false,3.7);
  }
}
function spectrumPanel(s) {
  const g=panel(s,36,128,"A","Combined transmission spectrum",
    visits+" visits with free visit and detector levels. Bars show marginal 1σ errors.");
  spectralPlot(g,[100,113,717,289],false);
  txt(g,22,360,data.spectralNote,15,C.sub);
  txt(g,22,380,"The shared colors include stellar and instrumental structure.",14,C.faint);
}
function visitPanel(s) {
  const g=panel(s,812,128,"B",data.comparisonTitle,data.comparisonSub);
  const rows=data.comparisons;
  const limits=d3.extent(rows.flatMap(r=>r.values.flatMap(v=>[v[0]-v[1],v[0]+v[1],0])));
  const x=d3.scaleLinear().domain(limits).nice(5).range([174,710]);
  const top=117,bottom=284;
  for(const tick of x.ticks(5)) {
    rule(g,x(tick),top-22,x(tick),bottom,C.grid,.8);
    txt(g,x(tick),bottom+21,String(tick).replace("-","−"),14,C.sub,400,"middle");
  }
  rule(g,x(0),top-22,x(0),bottom,C.sub,1.4,"5 4");
  rows.forEach((r,i)=>{
    const yy=top+i*(bottom-top-20)/Math.max(1,rows.length-1);
    txt(g,22,yy+5,r.label,16,C.text,600);
    r.values.forEach(([a,e],j)=>{
      const h=yy+(j?6:-6),color=colors[j];
      rule(g,x(a-e),h,x(a+e),h,color,2);
      rule(g,x(a-e),h-4,x(a-e),h+4,color);
      rule(g,x(a+e),h-4,x(a+e),h+4,color);
      point(g,x(a),h,color,4.8,!!j);
    });
  });
  rule(g,174,bottom,710,bottom,C.faint,1);
  txt(g,438,bottom+43,"Signed template amplitude (ppm)",15,C.sub,500,"middle");
  point(g,30,348,colors[0],4.5);txt(g,42,353,bandNames[0],15,C.sub);
  point(g,180,348,colors[1],4.2,true);txt(g,192,353,bandNames[1],15,C.sub);
  txt(g,22,379,data.comparisonNote,14,C.faint);
}
function modelPanel(s) {
  const g=panel(s,36,537,"C","Which spectrum fits the data?",
    "Change in BIC relative to the stellar model (H1). Smaller values are preferred.");
  const rows=Object.entries(data.models), base=data.models.H1.bic;
  const largest=d3.max(rows,([,m])=>m.bic-base);
  const x=d3.scaleLinear().domain([0,largest*1.04]).nice(4).range([240,655]);
  [0,...x.ticks(4).filter(v=>v>0)].forEach(v=>{
    rule(g,x(v),97,x(v),268,C.grid,.85);txt(g,x(v),289,v,14,C.sub,400,"middle");
  });
  const labels=["H0   Grey offsets","H1   Spots + faculae","H2   Abiotic-allowed mix","H3   Depleted mixture"];
  const ink=[C.faint,C.teal,C.sky,C.violet];
  rows.forEach(([k,m],i)=>{
    const d=m.bic-base, yy=112+i*46;
    txt(g,22,yy+6,labels[i],16,C.sub);
    if(d>0) rect(g,x(0),yy-4,x(d)-x(0),8,ink[i],"none",4);
    point(g,x(d),yy,ink[i],4.7);
    txt(g,728,yy+6,d===0?"0.0":signed(d),16,ink[i],600,"end");
  });
  txt(g,445,313,"ΔBIC",15,C.sub,500,"middle");
  rule(g,22,333,730,333,C.border);
  txt(g,22,359,"Shape-control blank tails",16,C.sub,500);
  txt(g,730,359,"Out-of-transit "+data.mock.toFixed(3)+"     ·     Odd/even "+data.parity.toFixed(3),16,C.text,600,"end");
}
function injectionPanel(s) {
  const g=panel(s,812,537,"D","Would an injected band repeat?",
    "Both stacked scores ≥4σ, plus at least two informative visits at ≥2σ.");
  const x=d3.scaleLinear().domain([-5,205]).range([83,439]);
  const y=d3.scaleLinear().domain([-4,105]).range([246,101]);
  axes(g,x,y,{xticks:[0,50,100,150,200],yticks:[0,25,50,75,100],xlabel:"Injected peak (ppm)",ylabel:"Recovered (%)",ytitleX:22});
  data.recovery.forEach((rows,j)=>{
    const xy=rows.map(r=>[x(r.ppm),y(r.repeat_fraction*100)]),color=colors[j];
    line(g,xy,color,2.4,j?"5 3":null);
    xy.forEach(p=>point(g,...p,color,j?3.5:4.7,!!j));
    txt(g,489,116+j*76,bandNames[j]+" at 100 ppm",15,C.sub,500);
    txt(g,489,152+j*76,(100*rows.find(r=>r.ppm===100).repeat_fraction).toFixed(2)+"%",32,color,650);
  });
  rule(g,22,313,730,313,C.border);
  txt(g,22,340,"Either carbon band repeated in noise alone",16,C.sub);
  txt(g,730,340,count(data.blankHits)+" / 65,536",19,C.teal,650,"end");
  txt(g,22,375,"Each level uses the same held-out blocks. Lines connect the four tested levels.",14,C.faint);
}
function fullFigure() {
  const s=create(1600,999);
  txt(s,36,36,"JWST  /  TRANSMISSION SPECTROSCOPY",15,C.teal,700).attr("letter-spacing",2.1);
  txt(s,36,87,data.name,43,C.text,650);
  txt(s,396,84,data.subtitle,25,C.sub);
  txt(s,1564,40,data.programs,16,C.sub,600,"end");
  txt(s,1564,76,"Referee diagnostics  ·  v1.0.0",15,C.faint,400,"end");
  spectrumPanel(s);visitPanel(s);modelPanel(s);injectionPanel(s);
  txt(s,36,965,"Conditional one-sided 95% upper limits on peak contrast    ·    CH₄  "+data.limits[0].toFixed(1)+
      " ppm at 3.3 µm     ·     CO₂  "+data.limits[1].toFixed(1)+" ppm at 4.3 µm.",18,C.sub);
  return s;
}
function thumbnail() {
  const s=create(984,520);
  txt(s,34,41,"JWST  /  TRANSMISSION SPECTROSCOPY",15,C.teal,650).attr("letter-spacing",1.8);
  txt(s,34,91,data.name,41,C.text,650);txt(s,34,128,data.subtitle,23,C.sub);
  spectralPlot(s,[108,194,658,405],true);
  rule(s,694,165,694,435,C.border,1.5);
  data.limits.forEach((v,j)=>{
    const yy=201+j*120;
    txt(s,722,yy,bandNames[j],17,colors[j],600);
    txt(s,722,yy+45,v.toFixed(1)+" ppm",35,C.text,650);
    txt(s,722,yy+73,"95% peak limit",17,C.sub);
  });
  txt(s,34,491,"Shared relative spectrum with 1σ errors. Limits condition on the stellar and noise models.",15,C.faint);
  return s;
}
async function png(svg,scale,id,filename) {
  const raw=new XMLSerializer().serializeToString(svg.node());
  const img=new Image();
  img.src="data:image/svg+xml;charset=utf-8,"+encodeURIComponent(raw);
  await img.decode();
  const canvas=document.createElement("canvas");
  canvas.width=Number(svg.attr("width"))*scale; canvas.height=Number(svg.attr("height"))*scale;
  canvas.getContext("2d").drawImage(img,0,0,canvas.width,canvas.height);
  const link=document.createElement("a");
  link.id="download-"+id;link.href=canvas.toDataURL("image/png");link.download=filename;
  link.textContent="Download "+filename;document.body.append(link);
}
const full=fullFigure(),thumb=thumbnail();
Promise.all([png(full,2,"figure","ADVERSARIAL_REFEREE_TESTS.png"),
             png(thumb,1,"thumb",data.slug+"-thumb.png")])
  .catch(e=>{document.body.append(String(e));});
