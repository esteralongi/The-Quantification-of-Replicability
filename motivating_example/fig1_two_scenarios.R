# fig1_two_scenarios.R
suppressMessages(library(rstan)); rstan_options(auto_write=TRUE); options(mc.cores=parallel::detectCores())

eps<-0.24; S<-6; col_meta<-"#2a78d6"; col_study<-"#1baf7a"
y_A <- c(0.216233,0.640135,0.809025,0.450369,0.351669,0.532570)
v_A <- c(0.040000,0.026667,0.010000,0.016000,0.010000,0.013333)
y_B <- c(0.218613,0.236203,0.661661,0.671939,0.698515,0.662098)
v_B <- c(0.010000,0.013333,0.040000,0.020000,0.020000,0.026667)

codeA<-"data{int<lower=1> S; vector[S] y; vector<lower=0>[S] v;}
parameters{real beta; real<lower=0> tau;}
model{beta~normal(0,1); tau~lognormal(log(0.5),0.5);
for(s in 1:S) target += normal_lpdf(y[s]|beta, sqrt(square(tau)+v[s]));}"
codeB<-"data{int<lower=1> S; vector[S] y; vector<lower=0>[S] v;}
parameters{ordered[2] mu; real<lower=0> tauw; real<lower=0.08,upper=0.92> w;}
model{mu~normal(0,1); tauw~normal(0,0.3);
for(s in 1:S){real sd1=sqrt(square(tauw)+v[s]);
target += log_mix(w, normal_lpdf(y[s]|mu[1],sd1), normal_lpdf(y[s]|mu[2],sd1));}}"
mA<-stan_model(model_code=codeA); mB<-stan_model(model_code=codeB)

fitA<-sampling(mA,data=list(S=S,y=y_A,v=v_A),chains=4,iter=20000,warmup=3000,seed=1,refresh=0,
               control=list(adapt_delta=0.99))
# B: molti piu draw effettivi (kernel stretti -> serve ESS alto)
fitB<-sampling(mB,data=list(S=S,y=y_B,v=v_B),chains=6,iter=60000,warmup=5000,seed=2,refresh=0,
               control=list(adapt_delta=0.995,max_treedepth=12))

pA<-rstan::extract(fitA); beta<-as.numeric(pA$beta); tau<-as.numeric(pA$tau)
pB<-rstan::extract(fitB); m1<-as.numeric(pB$mu[,1]); m2<-as.numeric(pB$mu[,2]); tw<-as.numeric(pB$tauw); ww<-as.numeric(pB$w)
M<-length(beta); MB<-length(m1)
sB<-summary(fitB)$summary
cat(sprintf("draws A=%d  B=%d | Rhat A/B=%.3f/%.3f | min ESS B=%.0f\n",
            M,MB,max(summary(fitA)$summary[,"Rhat"]),max(sB[,"Rhat"]),min(sB[,"n_eff"])))

## curve verdi + nuovo studio
hA<-list(beta=beta,tau=tau)
draw_study<-function(h,y,Z,vv){t2<-h$tau^2;wsh<-outer(t2,vv,function(a,b)a/(a+b));m<-sweep(wsh,2,y,`*`)+(1-wsh)*h$beta
sdc<-sqrt(1/outer(1/t2,1/vv,`+`));m+sdc*Z}
set.seed(7); Z<-matrix(rnorm(M*S),M,S); bsA<-draw_study(hA,y_A,Z,v_A)
bsB<-matrix(0,MB,S)
for(s in 1:S){V<-tw^2+v_B[s]; r1<-ww*dnorm(y_B[s],m1,sqrt(V)); r2<-(1-ww)*dnorm(y_B[s],m2,sqrt(V)); p1<-r1/(r1+r2)
k1<-runif(MB)<p1; muk<-ifelse(k1,m1,m2); prec<-1/tw^2+1/v_B[s]; mpost<-(muk/tw^2+y_B[s]/v_B[s])/prec
bsB[,s]<-mpost+sqrt(1/prec)*rnorm(MB)}
hetA<-tau; hetB<-sqrt(ww*(1-ww)*(m2-m1)^2+tw^2); meanB<-ww*m1+(1-ww)*m2
genA<-beta+tau*rnorm(M); pick1<-runif(MB)<ww; genB<-ifelse(pick1,m1,m2)+tw*rnorm(MB)
PmeanA<-mean(beta>eps); PgenA<-mean(genA>eps); PmeanB<-mean(meanB>eps); PgenB<-mean(genB>eps)

## curva blu = media esatta sui draw MCMC (niente lisciatura)
xg<-seq(-0.8,1.8,length.out=512)
blueA<-vapply(xg,function(z) mean(dnorm(z,beta,tau)),numeric(1))
blueB<-vapply(xg,function(z) mean(ww*dnorm(z,m1,tw)+(1-ww)*dnorm(z,m2,tw)),numeric(1))

cat("Heterogeneity (total between-study SD), median [95% CI]:\n")
cat(sprintf("  A (tau)     : %.3f  [%.3f, %.3f]\n", median(hetA),quantile(hetA,.025),quantile(hetA,.975)))
cat(sprintf("  B (total SD): %.3f  [%.3f, %.3f]\n", median(hetB),quantile(hetB,.025),quantile(hetB,.975)))
cat(sprintf("P(beta>eps) new study A=%.3f B=%.3f ; gen mean A=%.3f B=%.3f\n",PgenA,PgenB,PmeanA,PmeanB))
cat(sprintf("E[beta|y]: A=%.3f B=%.3f\n",mean(beta),mean(meanB)))

## figura
dr<-list(A=list(bs=bsA,gen=blueA),B=list(bs=bsB,gen=blueB))
plot_c<-function(dr,panels=c("A","B"),xlim=c(-0.8,1.8)){
  x<-seq(xlim[1],xlim[2],length.out=512); dens<-function(z)density(z,from=xlim[1],to=xlim[2],n=512,adjust=1.5)$y
  dmax<-max(sapply(dr,function(d)max(max(apply(d$bs,2,dens)),max(d$gen))))
  op<-par(mfrow=c(2,1),mar=c(3.4,3.8,0.9,0.8),mgp=c(2.1,0.6,0));on.exit(par(op))
  for(j in seq_along(dr)){d<-dr[[j]]
  plot(NA,xlim=xlim,ylim=c(0,1.1*dmax),xlab="standardized mean difference",ylab="density",bty="l",las=1,xaxt="n",yaxt="n")
  mtext(panels[j],side=3,line=-0.2,at=grconvertX(0.01,"nfc","user"),adj=0,font=2,cex=1)
  axis(1,at=seq(-0.5,1.5,0.5));axis(2,at=pretty(c(0,dmax)),las=1)
  abline(v=eps,col="grey30",lty=3,lwd=1.3);mtext(expression(epsilon),side=1,at=eps,line=0.1,cex=0.8,col="grey30")
  for(s in seq_len(ncol(d$bs)))lines(x,dens(d$bs[,s]),col=adjustcolor(col_study,0.85),lwd=1.3)
  lines(x,d$gen,col=col_meta,lwd=3.5)}
}
dir.create("figures",showWarnings=FALSE)
plot_c(dr); pdf("figures/fig1_correct.pdf",width=4.2,height=4.6);plot_c(dr);dev.off()
png("figures/fig1_correct.png",width=1150,height=1250,res=175);plot_c(dr);dev.off()
cat("\nsaved figures/fig1_correct.{pdf,png}\n")