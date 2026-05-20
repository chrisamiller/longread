library(edgeR)

a = read.table("merged_fsm_N2_R2_abundance.esp",sep="\t",header=T,check.names=F)
a.meta=a[,1:3]
a.data=a[,4:ncol(a)]
y <- DGEList(counts=a.data);
y <- calcNormFactors(y);
counts.cpm <- cpm(y, normalized.lib.sizes=TRUE)
write.table(cbind(a.meta,counts.cpm),"merged_fsm_N2_R2_abundance.cpm.tsv", sep="\t",row.names=F,quote=F)
