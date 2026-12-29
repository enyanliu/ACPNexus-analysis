# Run Rscript --vanilla 03_figures.R in this directory. Data are read only.
# Cairo, svglite and ragg render the same grid layout at 180 mm width.
library(grid)
getd=function(s)read.delim(file.path('results',paste0(s,'.tsv')),check.names=FALSE,stringsAsFactors=FALSE)
ink='#281D42';subt='#594E70';gridc='#E5DEEE';soft='#F7F4FC';purple='#6235AA';pink='#B92376';rose='#EC83B0';lav='#A689D4';purple2='#401885';neutral='#B8ABCC';white='#FFFFFF'
ft=function(x,y,s,size=7,cl=ink,b=1,j=0,rot=0)grid.text(s,x,y,just=c(j,.5),default.units='native',rot=rot,gp=gpar(col=cl,fontsize=size,fontfamily='Arial',fontface=b))
ln=function(x,y,X,Y,cl=gridc,lw=.7,style=1)grid.segments(x,y,X,Y,default.units='native',gp=gpar(col=cl,lwd=lw,lty=style,lineend='butt'))
boxx=function(x,y,w,h,col,edge=NA,l=.55)grid.rect(x,y,unit(w,'mm'),unit(h,'mm'),just=c('left','top'),default.units='native',gp=gpar(fill=col,col=edge,lwd=l))
point=function(x,y,r,col,edge=NA,w=.6)grid.circle(x,y,unit(r,'mm'),default.units='native',gp=gpar(fill=col,col=edge,lwd=w))
hd=function(x,y,k,title){ft(x,y,k,10,ink,2);ft(x+6,y+.08,title,8.35,ink,2)}
start=function(h){grid.newpage();pushViewport(viewport(xscale=c(0,180),yscale=c(h,0)));boxx(0,0,180,h,white)}
ax=function(lo,hi,a,b)function(v)a+(v-lo)*(b-a)/(hi-lo)
fmt=function(x,n=2)sub('^-','\u2212',sprintf(paste0('%.',n,'f'),x))
blend=function(z)rgb(colorRamp(c('#C72F7F','#F9F6FC','#5930A6'))(pmin(1,pmax(0,z*.5+.5))),maxColorValue=255)
axes=function(x,y,l,r,bot,top,xt,yt){
 for(t in yt){ln(l,y(t),r,y(t),if(t==0)'#A599B8'else '#ECE7F1',if(t==0).7 else .45,if(t==0)2 else 1);ft(l-1.6,y(t),fmt(t,0),6.6,subt,1,1)}
 for(t in xt){ln(x(t),bot,x(t),bot+1.2,subt,.65);ft(x(t),bot+3.7,fmt(t,0),6.6,subt,1,.5)}
 ln(l,top,l,bot,subt,.8);ln(l,bot,r,bot,subt,.8);ln(x(0),top,x(0),bot,'#B5A8C7',.7,2)}
fig7=function(){
 start(156)
 hd(1,3.4,'A','HiGom hits among 11,006 shared genes')
 m=getd('shared');g=getd('hits');g=g[g$matched,]
 stopifnot(nrow(m)==11006,nrow(g)==8)
 x=ax(-18,18,13.2,95);y=ax(-7.4,7.2,65.8,9.5)
 axes(x,y,13.2,95,65.8,9.5,seq(-15,15,5),seq(-6,6,3))
 ft(2,37.6,'HiGom selection, MAGeCK log\u2082 fold change',7,ink,1,.5,90)
 ft(54,75,'StAMP51.2 resistance, RNA log\u2082 fold change',7.2,ink,1,.5)
 point(x(m$log2FoldChange),y(m$MAGeCK_LFC),.31,'#7252A54D')
 hits=m[m$published_hit,]
 for(j in order(hits$down_both)){
  r=hits[j,];xx=x(r$log2FoldChange);yy=y(r$MAGeCK_LFC)
  co=if(r$down_both)pink else purple
  if(r$down_both){
   ex=if(r$Gene=='B4GALT5')38 else 26;ey=if(r$Gene=='B4GALT5')12.5 else 19.8
   ln(xx,yy,ex,ey,co,.85);ft(ex-1,ey,r$Gene,7.5,co,4,1)}
  point(xx,yy,if(r$down_both)1.35 else .88,co,white,.65)}
 point(18,55.6,.93,purple);ft(20.4,55.6,'Other matched hits',6.35,ink)
 point(18,60.1,.93,pink);ft(20.4,60.1,'DEGs down in R1 and R2',6.35,ink)
 hd(99,3.4,'B','Eight hits with expression data')
 ft(100,10.3,'Gene',6.7,subt,2);ft(126,10.3,'HiGom',6.7,subt,2,.5)
 ft(151.5,10.3,'StAMP51.2',6.7,subt,2,.5);ft(173,10.3,'Guides',6.7,subt,2,.5)
 ft(126,14.9,'MAGeCK',6.35,subt,1,.5);ft(144,14.9,'R1',6.55,subt,1,.5);ft(159,14.9,'R2',6.55,subt,1,.5);ft(173,14.9,'positive',6.35,subt,1,.5)
 for(i in 1:8){
 a=g[i,];yy=19.95+(i-1)*6.38;hi=a$down_both;cl=if(hi)pink else ink
 ft(100,yy,a$Gene,6.5,cl,if(hi)4 else 3)
 for(k in 1:3){
 v=c(a$MAGeCK_LFC,a$R1_fc,a$R2_fc)[k];xx=c(126,144,159)[k];w=if(k==1)17.3 else 14.5
 boxx(xx-w/2,yy-2.98,w,5.96,blend(v/5))
 ft(xx,yy,fmt(v),6.55,if(abs(v)>3)white else ink,if(hi)2 else 1,.5)}
 ft(173,yy,paste0(a$n_positive,'/',a$n_guides),6.6,cl,if(hi)2 else 1,.5)}
 ft(100,71.2,'Log\u2082 fold change',6.4,subt,2)
 for(k in 1:45)boxx(126+(k-1)*.86,69.94,.9,2.55,blend((k-23)/22))
 for(k in 1:3)ft(c(126,145.3,164.6)[k],75.1,c('\u22125','0','5')[k],6.05,subt,1,.5)
 ln(1,79.5,179,79.5)


 hd(1,84.2,'C','B4GALT5 expression in OCI-AML3 cells')
 b=getd('sample_values');tx=ax(5.9,8.6,20,81)
 for(t in seq(6,8.5,.5)){ln(tx(t),88.6,tx(t),108.5,gridc,.6);ft(tx(t),111.4,fmt(t,1),6.4,subt,1,.5)}
 for(i in 1:3){lab=c('Vehicle','R1','R2')[i];v=b$logCPM[b$group==lab];yy=91.3+7.15*(i-1);co=c('#837294',purple,pink)[i]
 ft(2,yy,lab,6.8,ink,2);ln(tx(min(v)),yy,tx(max(v)),yy,co,.75)
 point(tx(v),yy+c(-1.8,0,1.8),1,co,white,.55);ln(tx(median(v)),yy-2.35,tx(median(v)),yy+2.35,ink,1.0)}
 ft(50,116.2,'Expression (log\u2082 CPM)',6.85,ink,1,.5)
 hd(88,84.2,'D','Guide counts and enrichment in MM96L')
 h=getd('candidate_guides');tx=ax(-5.7,7.7,108,177)
 for(t in seq(-4,6,2)){ln(tx(t),88.6,tx(t),108.9,if(t==0)subt else gridc,.65,if(t==0)2 else 1);ft(tx(t),111.4,fmt(t,0),6.45,subt,1,.5)}
 for(i in 1:2){
 lab=c('B4GALT5','CCL5')[i];a=h[h$Gene==lab,];v=a$LFC;co=if(i==1)pink else purple;yy=93.6+10.1*(i-1)
 ft(89,yy,lab,6.85,ink,4);ln(tx(min(v)),yy,tx(max(v)),yy,co,.75)
 dy=if(i==1)c(-2.1,2.1,-2.1,2.1)else c(-2.1,2.1,-2.1,2.1)
 for(k in 1:4){
  point(tx(v[k]),yy+dy[k],.95,if(a$Control[k]<10)white else co,co,.75)
  side=if(v[k]<0 || (i==1 && v[k]<4)) -1 else 1;ft(tx(v[k])+side*1.6,yy+dy[k],a$Control[k],6.15,co,2,if(side<0)1 else 0)}
 ln(tx(median(v)),yy-1.6,tx(median(v)),yy+1.6,ink,.92)}
 ft(89,116.2,'Guide log\u2082 FC',6.65,ink)
 ft(122,116.2,'Labels show control read counts',6.45,subt)
 ln(1,120,179,120)
 hd(1,124.5,'E','RNA responses of genes tested by knockdown in melanoma')
 point(141,124.5,1,purple);ft(143.6,124.5,'R1',6.5,ink,2)
 point(158,124.5,1,white,pink,.85);ft(160.6,124.5,'R2',6.5,ink,2)
 e=getd("knockdown_genes");tx=ax(-2.5,2.5,25,102)
 for(t in seq(-2,2)){ln(tx(t),128.2,tx(t),148.4,if(t==0)subt else gridc,.65,if(t==0)2 else 1);ft(tx(t),151.8,fmt(t,0),6.3,subt,1,.5)}
 for(i in 1:3){
  gene=c('B4GALT5','UGCG','ST3GAL5')[i];a=e[e$Gene==gene,];yy=131.3+(i-1)*6.85
  ft(2,yy,gene,6.78,ink,4)
  for(k in 1:2){
   v=as.numeric(a[1,paste0('R',k,c('_fc','_lo','_hi'))])
   cl=c(purple,pink)[k];y=yy+c(-1.28,1.28)[k]
   ln(tx(v[2]),y,tx(v[3]),y,cl,.85)
   point(tx(v[1]),y,.87,if(k==1)cl else white,cl,.85)
   ft(c(124,161)[k],yy,paste0(fmt(v[1]),' (',fmt(v[2]),', ',fmt(v[3]),')'),6.32,cl,1,.5)}}
 ft(142,151.8,'RNA log\u2082 fold change (95% CI)',6.5,subt,1,.5)
 popViewport()
}


sup=function(){
 start(60)


 hd(1,4.0,'A','Baseline expression and StAMP51.2 sensitivity')
 d=getd('partial_ranks');a=d$expression;b=d$sensitivity
 u=getd('uncertainty');stopifnot(nrow(d)==684,abs(cor(a,b)-u$obs)<1e-7)
 xx=ax(-550,550,15,95);yy=ax(-550,550,48.0,14.3)
 axes(xx,yy,15,95,48.0,14.3,seq(-400,400,200),c(-400,0,400))
 ft(2.5,31.0,'Adjusted sensitivity rank',7,ink,1,.5,90)
 ft(55,56.4,'Adjusted B4GALT5 expression rank',7,ink,1,.5)
 point(xx(a),yy(b),.54,'#7442B77D')
 z=lm(b~a);ab=range(a);v=predict(z,newdata=data.frame(a=ab))
 ln(xx(ab[1]),yy(v[1]),xx(ab[2]),yy(v[2]),pink,1.35)
 ft(15,10.1,sprintf('n = %d      Partial \u03c1 = %s      Permutation P = %.3f',nrow(d),fmt(u$obs,3),u$perm_P),6.95,subt)
 hd(100,4.0,'B','Dose-specific associations')
 ft(101,11.0,'Dose (\u00b5M)',6.8,subt,2);ft(138.4,11.0,'Partial \u03c1',6.8,subt,2,.5);ft(177.4,11.0,'BH q',6.8,subt,2,1)
 ds=getd('joint_tests');ds=ds[ds$gene=='B4GALT5'&ds$endpoint!='sensitivity',]
 tx=ax(-.13,.045,120,164)
 for(t in c(-.10,-.05,0)){ln(tx(t),14.0,tx(t),46.5,if(t==0)subt else gridc,.65,if(t==0)2 else 1)
 ft(tx(t),50.3,if(t==0)'0' else fmt(t),6.3,subt,1,.5)}
 for(i in 1:4){
  v=ds$rho[i];y0=18.0+(i-1)*8.3;cl=if(i==4)pink else purple
  ft(101,y0,c('1.48','4.44','13.33','40.00')[i],7.2,ink)
  ln(tx(0),y0,tx(v),y0,cl,1.45);point(tx(v),y0,1.22,cl)
  ft(177.4,y0,fmt(ds$BH20[i],3),7,cl,if(i==4)2 else 1,1)
 }
 ft(142,56.4,'Tissue-adjusted rank correlation',7,ink,1,.5)
 popViewport()
}
export=function(id,h,draw){
 dir.create('figures',showWarnings=FALSE);id=file.path('figures',id)
 w=180/25.4
 ragg::agg_png(paste0(id,'_preview.png'),width=180,height=h,units='mm',res=172,background='white');draw();dev.off()
 if(!'preview'%in%commandArgs(TRUE)){
 svglite::svglite(paste0(id,'.svg'),width=w,height=h/25.4);draw();dev.off()
 cairo_pdf(paste0(id,'.pdf'),width=w,height=h/25.4,family='Arial');draw();dev.off()
 ragg::agg_png(paste0(id,'.png'),width=180,height=h,units='mm',res=600,background='white');draw();dev.off()
 ragg::agg_tiff(paste0(id,'.tiff'),width=180,height=h,units='mm',res=600,compression='lzw',background='white');draw();dev.off()}}

export('Fig7',156,fig7)
export('Supplementary_Fig_1',60,sup)


