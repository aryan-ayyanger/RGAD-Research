# Reconstructed standalone empirical analysis from manuscript and archived commands.
# Run from package root: Rscript R/empirical.R
library(readxl)
dir.create('results/empirical', recursive=TRUE, showWarnings=FALSE)
dir.create('data/extracted', showWarnings=FALSE)
unzip('data/InTaSet.zip', exdir='data/extracted')
files <- list.files('data/extracted', '\\.xlsx$', recursive=TRUE, full.names=TRUE)
tanks <- paste0('Tank',1:4); nm <- c('Time',tanks,'Pump1','Pump2')
read_record <- function(name) {p <- files[basename(files)==name]; stopifnot(length(p)==1); x <- read_excel(p); names(x) <- if(ncol(x)==8) c(nm,'Label') else nm; x}
dynamic <- function(x,step=10) {
 a <- seq(1,nrow(x)-step,by=step); b <- a+step
 ok <- sapply(seq_along(a),function(i) {z<-diff(x$Time[a[i]:b[i]]); all(is.finite(z)&z>0.05&z<0.15)})
 a<-a[ok]; b<-b[ok]; y<-as.data.frame(x[a,nm[-1]])
 for(t in tanks) y[[paste0('d',t)]]<-(x[[t]][b]-x[[t]][a])/(x$Time[b]-x$Time[a]); y
}
fit <- function(x) setNames(lapply(tanks,function(t) lm(as.formula(paste0('d',t,' ~ ',paste(nm[-1],collapse='+'))),data=x)),tanks)
residmat <- function(m,x) sapply(tanks,function(t) x[[paste0('d',t)]]-predict(m[[t]],newdata=x))
writeout <- function(x,n) write.csv(x,file.path('results/empirical',paste0(n,'.csv')),row.names=FALSE)
chi <- qchisq(.95,4); delta <- .5
info <- function(H,S) crossprod(H,solve(S,H))
metrics <- function(J) {v<-eigen((J+t(J))/2,symmetric=TRUE,only.values=TRUE)$values; l<-min(v); c(minimum_information=l,radius=sqrt(chi/l),PDR=delta^2*l/chi)}
mode <- lapply(1:2,function(i){
 prefix<-paste0('InTaSet-ID-4T-M',i,'_'); tr<-dynamic(read_record(paste0(prefix,'Training.xlsx'))); te<-dynamic(read_record(paste0(prefix,'Testing.xlsx'))); m<-fit(tr); R<-residmat(m,tr); T<-residmat(m,te); H<--do.call(rbind,lapply(m,function(z) coef(z)[tanks])); S<-cov(R); E<-sweep(T,2,colMeans(R),'-'); J<-info(H,S)
 perf<-data.frame(mode=i,tank=tanks,RMSE=sqrt(colMeans(T^2)),MAE=colMeans(abs(T)),R2=sapply(seq_along(tanks),function(j){v<-te[[paste0('d',tanks[j])]];1-sum(T[,j]^2)/sum((v-mean(v))^2)})); writeout(perf,paste0('prediction_M',i)); writeout(H,paste0('signature_M',i)); writeout(S,paste0('covariance_M',i)); writeout(data.frame(mode=i,rank=qr(H)$rank,t(metrics(J)),coverage=mean(rowSums((E%*%solve(S))*E)<=chi),covariance_transfer=norm(cov(T)-S,'F')/norm(cov(T),'F')),paste0('information_M',i)); list(H=H,R=R,T=T,S=S)
})
block <- function(R,N) {K<-nrow(R)%/%N; t(vapply(seq_len(K),function(i) colMeans(R[((i-1)*N+1):(i*N),,drop=FALSE]),numeric(4)))}
getS <- function(m,N,method) if(method=='independent') m$S/N else cov(block(m$R,N))
validate <- function(ns,method){
 active<-which(ns>0); K<-min(sapply(active,function(i)nrow(mode[[i]]$T)%/%ns[i])); J<-matrix(0,4,4); rhs<-matrix(0,4,K)
 for(i in active){m<-mode[[i]]; N<-ns[i]; S<-getS(m,N,method); E<-sweep(block(m$T,N)[seq_len(K),,drop=FALSE],2,colMeans(m$R),'-'); J<-J+info(m$H,S); rhs<-rhs+crossprod(m$H,solve(S,t(E)))}
 err<-t(solve(J,rhs)); en<-sqrt(rowSums(err^2)); data.frame(M1=ns[1],M2=ns[2],method=method,blocks=K,RMSE=sqrt(mean(err^2)),coverage=mean(rowSums((err%*%J)*err)<=chi),observed95=unname(quantile(en,.95)),success=mean(en<=delta),t(metrics(J)))
}
methods<-c('independent','block'); duration<-do.call(rbind,lapply(methods,function(m) do.call(rbind,lapply(c(1,2,5,10,20),function(n) rbind(validate(c(n,0),m),validate(c(0,n),m)))))); writeout(duration,'duration')
allocation<-do.call(rbind,lapply(methods,function(method) do.call(rbind,lapply(0:20,function(n){ns<-c(n,20-n); J<-matrix(0,4,4); for(i in which(ns>0)) J<-J+info(mode[[i]]$H,getS(mode[[i]],ns[i],method)); data.frame(M1=n,M2=20-n,method=method,t(metrics(J)))})))); writeout(allocation,'allocation_grid')
heldout<-do.call(rbind,lapply(methods,function(m) {g<-subset(allocation,method==m); best<-g[which.max(g$minimum_information),]; rbind(validate(c(20,0),m),validate(c(0,20),m),validate(c(best$M1,best$M2),m))})); writeout(heldout,'heldout_allocation')
clean<-read_record('InTaSet-FD-Training.xlsx'); k<-floor(.7*nrow(clean)); tr<-dynamic(clean[seq_len(k),]); ca<-dynamic(clean[(k+1):nrow(clean),]); model<-fit(tr); R<-residmat(model,ca); mu<-colMeans(R); sdv<-apply(R,2,sd); standardize<-function(R) sweep(sweep(R,2,mu,'-'),2,sdv,'/'); Z<-standardize(R); threshold<-apply(abs(Z),2,quantile,.99)
fd<-lapply(0:3,function(i){z<-if(i==0) Z else standardize(residmat(model,dynamic(read_record(paste0('InTaSet-FD-Scenario',i,'.xlsx'))))); data.frame(scenario=i,tank=tanks,exceedance_percent=100*colMeans(sweep(abs(z),2,threshold,'>')),standardized_RMS=sqrt(colMeans(z^2))) }); writeout(do.call(rbind,fd),'recorded_faults')
writeLines(capture.output(sessionInfo()),'results/empirical/sessionInfo.txt')
