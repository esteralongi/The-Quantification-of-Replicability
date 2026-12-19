# all10_ml5.R 

# Many Labs 5 studies, fitted with the application model (LOO prior, eps=0.2)
# Green = replication laboratories, ORANGE = original study,
# purple = meta-analytic posterior (mu_beta), shaded = |effect| < eps.
suppressMessages({library(rstan); library(metafor); library(dplyr)})
options(mc.cores=parallel::detectCores()); rstan_options(auto_write=TRUE)
source("fit_cache.R")   # reuse the fits saved by ml5_all_studies.R (identical to Table 1)


U <- "~/path/to/many_labs_5/"                     # edit
OUT <- "figures/all10_ml5.png"                    # saved in figures/ like the other figures

EPS<-0.2; SEED<-42; ITER<-6000                     
col_study<-"#1baf7a"; col_meta<-"#6a3d9a"; col_orig<-"#e8702a"   

raw<-read.csv(paste0("data/ml5_single_effects.csv"),stringsAsFactors=FALSE)
to_r<-function(m,v,rev){r<-case_when(m%in%c("pseudo R2","eta sq")~sqrt(v),m%in%c("d","g")~v/sqrt(v^2+4),TRUE~v);ifelse(rev=="yes",-r,r)}
all_ml5<-raw%>%mutate(r=to_r(ES.Metric,Value,Reverse),t=r*sqrt(N-2)/sqrt(1-r^2),d=2*t/sqrt(N))
tau_ml5<-all_ml5%>%filter(Version%in%c("RP:P","Revised"))%>%mutate(vd=4/N)%>%group_by(Study)%>%
  group_modify(~tibble(tau=sqrt(rma(d,vd,data=.x,method="REML")$tau2)))%>%ungroup()
make_pr<-function(s)list(nu=3,mu_beta=0,scale_beta=0.5,mu_alpha=0,scale_alpha=1,mu_sig=1,scale_sig=0.5,mu_tau_beta=0,scale_tau_beta=s,mu_tau_alpha=0,scale_tau_alpha=0.1,mu_tau_sig=0,scale_tau_sig=0.1)
sd_base<-function(dd,pr)list(S=nrow(dd),n0=as.array(dd$N/2),n1=as.array(dd$N/2),ybar0=as.array(rep(0,nrow(dd))),ybar1=as.array(dd$d),ss=as.array(dd$N-2),nu=pr$nu,
                             prior_mu_beta=pr$mu_beta,prior_scale_beta=pr$scale_beta,prior_mu_alpha=pr$mu_alpha,prior_scale_alpha=pr$scale_alpha,prior_mu_sig=pr$mu_sig,prior_scale_sig=pr$scale_sig,
                             prior_mu_tau_beta=pr$mu_tau_beta,prior_scale_tau_beta=pr$scale_tau_beta,prior_mu_tau_alpha=pr$mu_tau_alpha,prior_scale_tau_alpha=pr$scale_tau_alpha,prior_mu_tau_sig=pr$mu_tau_sig,prior_scale_tau_sig=pr$scale_tau_sig)
mod_c <-stan_model(paste0("models/ss_hierarchical.stan"))
mod_nc<-stan_model(paste0("models/ss_hierarchical_nc.stan"))
NC<-"van Dijk"
LAB<-c("Albarracin S5"="Albarracin et al., Study 5","Albarracin S7"="Albarracin et al., Study 7",
       "Crosby"="Crosby et al.","Forster"="Forster et al.","LoBue"="LoBue & DeLoache",
       "Payne"="Payne et al., Study 4","Risen"="Risen & Gilovich","Shnabel"="Shnabel & Nadler",
       "van Dijk"="van Dijk et al.","Vohs"="Vohs & Schooler")

fit1<-function(nm){
  dat<-all_ml5%>%filter(Study==nm,Version%in%c("Original","Revised"))%>%
    arrange(Version!="Original",Site)%>%select(Site,Version,N,d)   # Original first
  is_orig<-dat$Version=="Original"
  s<-unname(quantile(tau_ml5$tau[tau_ml5$Study!=nm],0.9))/qt(0.95,3)
  mod<-if(nm%in%NC)mod_nc else mod_c
  ## reuse the exact fit from ml5_all_studies.R (Table 1). Cache miss -> fit at ITER (may
  ## differ from Table 1 for studies that needed more iterations: run ml5_all_studies.R first).
  key<-fit_key(nm,"loo_ml5","sceptical")
  fit<-fit_or_load(key,function() sampling(mod,data=sd_base(dat,make_pr(s)),chains=4,iter=ITER,seed=SEED,refresh=0,control=list(adapt_delta=0.99,max_treedepth=18)))
  arr<-rstan::extract(fit,pars="beta",permuted=FALSE); beta<-sapply(seq_len(nrow(dat)),function(k)as.vector(arr[,,sprintf("beta[%d]",k)]))
  mu<-as.vector(rstan::extract(fit,pars="mu_beta",permuted=FALSE)[,,"mu_beta"]); tau<-as.vector(rstan::extract(fit,pars="tau_beta",permuted=FALSE)[,,"tau_beta"])
  list(label=LAB[[nm]],site=dat$Site,d=dat$d,S=nrow(dat),is_orig=is_orig,beta=beta,mu=mu,
       Prel_study=colMeans(abs(beta)>EPS),Prel_meta=mean(abs(mu)>EPS),tau_median=median(tau),
       rhat=max(summary(fit)$summary[,"Rhat"],na.rm=TRUE))
}
fits<-lapply(names(LAB),fit1); names(fits)<-names(LAB)
ord<-order(sapply(fits,function(f)f$tau_median))      # low -> high heterogeneity
fits<-fits[ord]

cat("\n==== all 10 ML5 studies (eps=0.2), low to high heterogeneity ====\n")
for(nm in names(fits)){f<-fits[[nm]];cat(sprintf("%-26s tau_med=%.3f  P(|beta|>eps)=%.3f  maxRhat=%.3f\n",f$label,f$tau_median,f$Prel_meta,f$rhat))}

BW<-1.5; BW_META<-3
XLIM<-range(unlist(lapply(fits,function(f)c(f$d,quantile(f$mu,c(.01,.99))))))+c(-0.2,0.2)
plot_panel<-function(f, xl=XLIM){
  x<-seq(xl[1],xl[2],length.out=1024)
  dens<-function(z)density(z,from=xl[1],to=xl[2],n=1024,adjust=BW)$y
  dens_m<-function(z)density(z,from=xl[1],to=xl[2],n=1024,adjust=BW_META)$y
  dmax<-max(c(sapply(seq_len(f$S),function(s)max(dens(f$beta[,s]))),max(dens_m(f$mu))))
  par(mar=c(2.2,2.8,3.0,0.6),mgp=c(1.5,0.5,0))
  plot(NA,xlim=xl,ylim=c(0,1.1*dmax),xlab="",ylab="",bty="l",las=1,xaxt="n",yaxt="n")
  rect(-EPS,0,EPS,1.1*dmax,col="grey94",border=NA); abline(v=c(-EPS,EPS),col="grey45",lty=3,lwd=1)
  axis(1,cex.axis=0.9); axis(2,at=pretty(c(0,dmax),n=3),las=1,cex.axis=0.9)      # y-axis shown, as in the other figures
  for(s in which(!f$is_orig))lines(x,dens(f$beta[,s]),col=adjustcolor(col_study,0.8),lwd=1.1)  # replications
  for(s in which(f$is_orig)) lines(x,dens(f$beta[,s]),col=col_orig,lwd=1.1)                     # original (same width)
  lines(x,dens_m(f$mu),col=col_meta,lwd=3)                                                       # meta-analytic posterior of mu_beta
  rug(f$d[!f$is_orig],col="#0f6e4a",lwd=1.2,ticksize=0.04)        # observed replication estimates
  rug(f$d[ f$is_orig],col=col_orig, lwd=1.2,ticksize=0.04)        # observed original estimate
  title(main=f$label,cex.main=1.1,font.main=1,line=1.9)
  mtext(bquote(P(group("|",beta,"|") > epsilon ~ "|" ~ y) == .(sprintf("%.2f",f$Prel_meta)) ~~~
                 hat(tau)[beta] == .(sprintf("%.2f",f$tau_median)) ~~~ S == .(f$S)),
        side=3,line=0.2,cex=0.72,col="grey30")
}
draw_all<-function(){
  par(mfrow=c(5,2),oma=c(2.4,2.6,0.4,0.4))
  for(nm in names(fits))plot_panel(fits[[nm]])
  mtext("effect (Cohen's d)",side=1,outer=TRUE,line=0.9,cex=0.9)
  mtext("posterior density",side=2,outer=TRUE,line=1.1,cex=0.9)
}

dir.create("figures", showWarnings=FALSE)
png(OUT,width=1550,height=2050,res=155); draw_all(); dev.off()
pdf(sub("\\.png$",".pdf",OUT),width=10,height=13.2); draw_all(); dev.off()
cat(sprintf("\nsaved %s (+ %s)\n",OUT,sub("\\.png$",".pdf",OUT)))

# two-study version: Albarracin Study 5 and Vohs, same green/orange/purple lines 
OUT2<-"figures/ml5_two_studies.png"
draw_two<-function(){
  two<-c("Albarracin S5","Vohs")                                           # A, B as in the SI
  xl2<-range(unlist(lapply(fits[two],function(f)c(f$d,quantile(f$mu,c(.01,.99))))))+c(-0.2,0.2)
  par(mfrow=c(1,2),oma=c(2.4,2.6,0.4,0.4))
  for(i in seq_along(two)){
    plot_panel(fits[[two[i]]], xl2)
    mtext(LETTERS[i],side=3,line=1.9,adj=0,font=2,cex=1.1,col="grey20")     # panel label A / B
  }
  mtext("effect (Cohen's d)",side=1,outer=TRUE,line=0.9,cex=0.9)
  mtext("posterior density",side=2,outer=TRUE,line=1.1,cex=0.9)
}
png(OUT2,width=1100,height=620,res=155); draw_two(); dev.off()
pdf(sub("\\.png$",".pdf",OUT2),width=7.2,height=4); draw_two(); dev.off()
cat(sprintf("saved %s (+ %s)\n",OUT2,sub("\\.png$",".pdf",OUT2)))
