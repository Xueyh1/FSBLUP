# Plot individual post-warmup repetitions and join the medians.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
r <- subset(read.delim(args[1]),warmup==0)
sizes <- sort(unique(r$N))
axis.labels <- vapply(sizes,function(n) {
  snp <- unique(r$SNP[r$N==n])
  paste(format(n,big.mark=","),snp,sep="\n")
},character(1))
png(args[2],width=1420,height=620,res=175)
par(mfrow=c(1,2),mar=c(4.9,4.1,.8,.8),las=1,mgp=c(2.7,.7,0))
for(metric in c("wall","rss")){
  div <- if(metric=="rss") 1024 else 1
  y <- r[[metric]]/div
  medians <- vapply(sizes,function(n) median(y[r$N==n]),numeric(1))
  at <- seq_along(sizes)
  plot(at,medians,type="n",xaxt="n",xlab="",ylab=if(metric=="rss") "Peak RSS (MiB)" else "Wall time (s)",
       ylim=c(0,max(y)*1.12),xlim=range(at)+c(-.15,.15),bty="l")
  abline(h=axTicks(2),col="#e0e4e7",lwd=.7)
  axis(1,at=at,labels=axis.labels,padj=.5)
  mtext("Individuals / SNPs",1,3.65)
  points(match(r$N,sizes),y,pch=21,bg="white",col="#35818c",cex=.9)
  lines(at,medians,type="o",pch=16,col="#173f59",lwd=1.8,cex=.7)
}
invisible(dev.off())
