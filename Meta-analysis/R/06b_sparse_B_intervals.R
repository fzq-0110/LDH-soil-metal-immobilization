root<-module_args[1]
rd<-function(n)read.csv(file.path(root,n),fileEncoding='UTF-8',na.strings=c('','NA'),check.names=FALSE)
p<-rd('results/pooled_B.csv');a<-rd('data/assignments.csv');defs<-rd('data/definitions.csv');out<-list()
for(i in which(!is.finite(p$Pooled_IE)&p$Article_n>=2L&p$Article_n<=4L)){
 r<-p[i,];dd<-defs[defs$Group_ID==r$Group_ID,]
 if(dd$Allow_model[1]!=1L)next
 z<-a[a$Group_ID==r$Group_ID&a$Interval_order==r$Interval_order,];z<-z[order(z$Observation_ID),]
 av<-tapply(z$RR,z$Article_ID,mean);set.seed(20261130L+i)
 boot<-replicate(2000L,mean(sample(unname(av),length(av),TRUE)));se<-sd(boot)
 if(!is.finite(se)||se<=0)next
 ci<-quantile(boot,c(.025,.975));file<-paste0('models/',r$Group_ID,'.sparse.',r$Interval_order,'.bootstrap.rds')
 saveRDS(list(Article_means=av,Bootstrap_means=boot,Observation_ID=z$Observation_ID,Seed=20261130L+i),file.path(root,file))
 stopifnot(length(unique(z$Article_ID))==r$Article_n,nrow(z)==r$k)
 out[[length(out)+1L]]<-data.frame(Group_ID=r$Group_ID,Interval_order=r$Interval_order,IE=mean(av),SE=se,CI_low=ci[1],CI_high=ci[2],Seed=20261130L+i,Model_file=file,Status='Exploratory supplemental: 2-4 Article_IDs; does not replace original support decision',row.names=NULL)
}
write.csv(do.call(rbind,out),file.path(root,'results/B_sparse_exploratory.csv'),row.names=FALSE,na='',fileEncoding='UTF-8')
for(j in seq_along(out)){
 r<-out[[j]];o<-readRDS(file.path(root,r$Model_file));z<-a[a$Group_ID==r$Group_ID&a$Interval_order==r$Interval_order,];z<-z[order(z$Observation_ID),]
 stopifnot(identical(as.character(o$Observation_ID),as.character(z$Observation_ID)),abs(r$IE-mean(tapply(z$RR,z$Article_ID,mean)))<1e-12,abs(r$SE-sd(o$Bootstrap_means))<1e-12,max(abs(c(r$CI_low,r$CI_high)-quantile(o$Bootstrap_means,c(.025,.975))))<1e-12)
}
cat('Supplemental sparse B intervals and saved bootstrap checks:',length(out),'\n')
