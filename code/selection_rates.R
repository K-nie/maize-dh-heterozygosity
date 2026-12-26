# Selection simulation at other shares of heterozygous lines and numbers selected
# Usage (from the repository root): Rscript code/selection_rates.R <output csv>
args0<-commandArgs(TRUE); commandArgs<-function(...) character(0); source("code/selection_simulation.R")
g<-rbind(expand.grid(r=1:80,trial=c("per_se","testcross","mixed_dna"),rate=c(.05,.10,.30),nSel=20,stringsAsFactors=FALSE),expand.grid(r=1:80,trial=c("per_se","testcross","mixed_dna"),rate=.16,nSel=c(10,40),stringsAsFactors=FALSE))
R<-parallel::mclapply(seq_len(nrow(g)),function(i){v<-try(one(3000+g$r[i],g$trial[i],.4,.3,rate=g$rate[i],nSel=g$nSel[i]),silent=TRUE); if(inherits(v,"try-error")) rep(NA_real_,7) else v},mc.cores=2)
R<-do.call(rbind,R); colnames(R)<-c("keep.gain","keep.het","drop.gain","drop.het","model.gain","model.het","vigour"); write.csv(cbind(g,R),args0[1],row.names=FALSE)
