# fig1_two_scenarios_final.R

sigma<-1; eps<-0.24; m0<-0; A2<-1; mlog<-log(0.5); slog<-0.50; Tdraw<-40000
mu<-0.5; sdev<-0.32; col_meta<-"#2a78d6"; col_study<-"#1baf7a"
rescale<-function(x) mu+(x-mean(x))*sdev/sqrt(mean((x-mean(x))^2))
bg<-seq(-1.5,2.5,length.out=401); tg<-seq(0.005,2.5,length.out=500); G<-expand.grid(beta=bg,tau=tg)
grid_post<-function(y,vv){ll<-0;for(s in seq_along(y)){V<-G$tau^2+vv[s];ll<-ll-0.5*log(V)-0.5*(y[s]-G$beta)^2/V}
lp<-dnorm(G$beta,m0,sqrt(A2),log=TRUE)+dlnorm(G$tau,mlog,slog,log=TRUE);w<-exp(ll+lp-max(ll+lp));w/sum(w)}
draw_hyper<-function(w,Tn=Tdraw){idx<-sample.int(nrow(G),Tn,TRUE,prob=w);list(beta=G$beta[idx],tau=G$tau[idx])}
draw_study<-function(h,y,Z,vv){t2<-h$tau^2;wsh<-outer(t2,vv,function(a,b)a/(a+b));m<-sweep(wsh,2,y,`*`)+(1-wsh)*h$beta
sdc<-sqrt(1/outer(1/t2,1/vv,`+`));m+sdc*Z}
meta_summary<-function(y,vv){w<-grid_post(y,vv);c(E_beta=sum(w*G$beta),E_tau=sum(w*G$tau))}
match_meta<-function(y,target,vv){f<-function(p){y2<-mean(y)+p[1]+exp(p[2])*(y-mean(y));sum((meta_summary(y2,vv)-target)^2)}
p<-optim(c(0,0),f,control=list(reltol=1e-12))$par;mean(y)+p[1]+exp(p[2])*(y-mean(y))}
pop_normal<-function(S)rescale(rnorm(S))
pop_mixture<-function(S,centers,n_low,sd_within=0.15){high<-rep(c(0,1),c(n_low,S-n_low));rescale(ifelse(high==1,centers[2],centers[1])+rnorm(S,0,sd_within))}
set.seed(26);invisible(pop_mixture(6,c(-1,1),3));y_C<-pop_mixture(6,c(-2,1),2);set.seed(70);y_A<-pop_normal(6)
n_A<-numeric(6);n_A[order(y_A)]<-c(100,400,250,300,150,400);n_C<-numeric(6);n_C[order(y_C)]<-c(400,300,100,150,200,200)
v_A<-(2*sigma/sqrt(n_A))^2;v_C<-(2*sigma/sqrt(n_C))^2
y_C2<-match_meta(y_C,meta_summary(y_A,v_A),v_C); S<-6
COMPRESS<-0.7; y_C2<-mean(y_C2)+COMPRESS*(y_C2-mean(y_C2))  
cat("B study estimates after compression:",round(sort(y_C2),2),"\n")
qf<-function(x,w,p){o<-order(x);x<-x[o];w<-w[o]/sum(w);x[sapply(p,function(q)which(cumsum(w)>=q)[1])]}

COMPRESS_A<-0.60; y_A<-mean(y_A)+COMPRESS_A*(y_A-mean(y_A))

# A: GAUSSIAN 
wA<-grid_post(y_A,v_A); hA<-draw_hyper(wA); Z<-matrix(rnorm(Tdraw*S),Tdraw,S)
bsA<-draw_study(hA,y_A,Z,v_A)                 # green: study-specific posteriors
bhatA<-median(hA$beta); tauhatA<-median(hA$tau)   # plug-in generative parameters (posterior medians)
genfunA<-function(x) dnorm(x,bhatA,tauhatA)       # blue: generative distribution N(beta, tau_beta)
hetA<-tauhatA                                     # tau = SD of the blue (generative) curve, by construction
hetA_draws<-hA$tau                               # per-draw heterogeneity (for the 95% CI only)
PmeanA<-mean(hA$beta>eps); PgenA<-pnorm(eps,bhatA,tauhatA,lower.tail=FALSE)

# B: MIXTURE 
mu1g<-seq(-0.6,1.2,length.out=40);mu2g<-seq(-0.2,1.7,length.out=44);tauwg<-seq(0.01,1.0,length.out=34);wg<-seq(0.08,0.92,length.out=15)
GM<-expand.grid(mu1=mu1g,mu2=mu2g,tauw=tauwg,w=wg);GM<-GM[GM$mu1<=GM$mu2,]
ll<-numeric(nrow(GM));for(s in 1:S){V<-GM$tauw^2+v_C[s];ll<-ll+log(GM$w*dnorm(y_C2[s],GM$mu1,sqrt(V))+(1-GM$w)*dnorm(y_C2[s],GM$mu2,sqrt(V)))}
lp<-dnorm(GM$mu1,0,1,log=TRUE)+dnorm(GM$mu2,0,1,log=TRUE)+dnorm(GM$tauw,0,0.3,log=TRUE)
wt<-exp(ll+lp-max(ll+lp));wt<-wt/sum(wt)
idx<-sample.int(nrow(GM),Tdraw,TRUE,prob=wt)
m1<-GM$mu1[idx];m2<-GM$mu2[idx];tw<-GM$tauw[idx];ww<-GM$w[idx]
# blue: generative distribution (2-component mixture) at plug-in posterior medians
m1h<-median(m1); m2h<-median(m2); twh<-median(tw); wh<-median(ww)
genfunB<-function(x) wh*dnorm(x,m1h,twh)+(1-wh)*dnorm(x,m2h,twh)
# green: study-specific posteriors under the mixture
bsB<-matrix(0,Tdraw,S)
for(s in 1:S){V<-tw^2+v_C[s]; r1<-ww*dnorm(y_C2[s],m1,sqrt(V)); r2<-(1-ww)*dnorm(y_C2[s],m2,sqrt(V)); p1<-r1/(r1+r2)
k1<-runif(Tdraw)<p1; muk<-ifelse(k1,m1,m2); prec<-1/tw^2+1/v_C[s]; mpost<-(muk/tw^2+y_C2[s]/v_C[s])/prec
bsB[,s]<-mpost+sqrt(1/prec)*rnorm(Tdraw)}
hetB<-sqrt(wh*(1-wh)*(m2h-m1h)^2+twh^2)       # tau = SD of the blue (generative) curve (plug-in)
hetB_draws<-sqrt(ww*(1-ww)*(m2-m1)^2+tw^2)    # per-draw heterogeneity (for the 95% CI only)
meanB<-ww*m1+(1-ww)*m2; PmeanB<-mean(meanB>eps)
PgenB<-wh*pnorm(eps,m1h,twh,lower.tail=FALSE)+(1-wh)*pnorm(eps,m2h,twh,lower.tail=FALSE)

# figure
dr<-list(A=list(bs=bsA,genfun=genfunA),B=list(bs=bsB,genfun=genfunB))
plot_c<-function(dr,panels=c("A","B"),xlim=c(-0.8,1.8)){
  x<-seq(xlim[1],xlim[2],length.out=512); dens<-function(z)density(z,from=xlim[1],to=xlim[2],n=512,adjust=1.5)$y
  dmax<-max(sapply(dr,function(d)max(max(apply(d$bs,2,dens)),max(d$genfun(x)))))
  op<-par(mfrow=c(2,1),mar=c(3.4,3.8,0.9,0.8),mgp=c(2.1,0.6,0));on.exit(par(op))
  for(j in seq_along(dr)){d<-dr[[j]]
  plot(NA,xlim=xlim,ylim=c(0,1.1*dmax),xlab="effect",ylab="density",bty="l",las=1,xaxt="n",yaxt="n")
  mtext(panels[j],side=3,line=-0.2,at=grconvertX(0.01,"nfc","user"),adj=0,font=2,cex=1)
  axis(1,at=seq(-0.5,1.5,0.5));axis(2,at=pretty(c(0,dmax)),las=1)
  abline(v=eps,col="grey30",lty=3,lwd=1.3);mtext(expression(epsilon),side=1,at=eps,line=0.1,cex=0.8,col="grey30")
  for(s in seq_len(ncol(d$bs)))lines(x,dens(d$bs[,s]),col=adjustcolor(col_study,0.85),lwd=1.3)
  lines(x,d$genfun(x),col=col_meta,lwd=3.5)}
}
dir.create("figures",showWarnings=FALSE)
plot_c(dr); pdf("figures/fig1_correct.pdf",width=4.2,height=4.6);plot_c(dr);dev.off()
png("figures/fig1_correct.png",width=1150,height=1250,res=175);plot_c(dr);dev.off()
cat("\nsaved figures/fig1_correct.{pdf,png}\n")
