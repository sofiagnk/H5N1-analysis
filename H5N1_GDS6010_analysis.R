data=read.table("GDS6010.clean.txt",header=T, sep='\t')
View(data)
dim(data)
b <- data[1:41095, 3:ncol(data)]
View(b)
non_numeric_columns <- !sapply(b, is.numeric)
b[, non_numeric_columns] <- lapply(b[, non_numeric_columns], function(x) as.numeric(as.character(x)))
b <- log(b)
b <- na.omit(b)
boxplot(b)
library(matrixStats)
mo <- colMeans(b)
sds <- colSds(as.matrix(b))
c <- t(b)
d <- t((c - mo) / sds)
data1 <- d[, c(1:6, 13:18)]
time_points <- c(rep(6, 6), rep(24, 6))
time_points <- c(rep(6, 6), rep(24, 6))
time <- factor(time_points, levels = c(6, 24))
inf <- factor(rep(rep(c('in', 'contr'), each=3), 2))
group=paste(time,inf, sep='')
design <- model.matrix(~0+group)
fit1=lmFit(data1, design)
contrast <- makeContrasts(group24in- group6in, levels=design) 
fit2=contrasts.fit(fit1, contrast)
fit2 <- eBayes(fit2)
topTable(fit2)
results <- topTable(fit2)
geneNames <- rownames(results)
top_gene_names=a[c(3881,5866,7621,28606, 16202, 2867, 39283, 9184,21277,18856),2]
geneNames=data[c(3882,  5867,7622, 28607, 16203, 2868, 39284, 9185,21278,18857),2]
conditions <- factor(rep(rep(c('H5N1', 'control'), each=3), 3))
time_points <- factor(c(rep("Time1", 6), rep("Time2", 6), rep("Time3", 6)))
results <- list()
for (i in 1:nrow(d)) {
  gene_expression <- d[i,]  
  model <- lm(gene_expression ~ time_points * conditions)
  results[[i]] <- summary(model)
}
print(results[[nrow(d)]])
conditions <- factor(rep(rep(c('H5N1', 'control'), each=3), 3))
conditions
time_points <- factor(c(rep("Time1", 6), rep("Time2",6), rep("Time3",6)))
time_points
design <- model.matrix(~0+conditions + time_points)
design
library(limma)

fit <- lmFit(d, design)
contrast_matrix=makeContrasts(H5N1vsControl = conditionscontrol - conditionsH5N1, levels = design)


fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)
# Διαφοροποιημένα γονίδια
results <- topTable(fit2)
geneNames <- rownames(results)
geneNames
geneNames=data[c(2433, 32765, 35505, 13930, 28175, 15830, 21370, 26463, 40737, 39366),2]
top_genes <- topTable(fit2, adjust = "fdr", number = 100, sort.by = "P")
top_genes
top_gene_names= rownames(top_genes)

hsmart <- useMart(dataset = "hsapiens_gene_ensembl", host = "https://jan2024.archive.ensembl.org", biomart="ensembl")
# Λήψη των υποκινητών για τα 100 γονίδια
promoters <- getBM(attributes = c("ensembl_gene_id", "entrezgene_id", "hgnc_symbol"),
                   filters = "entrezgene_id",
                   values = top_gene_names,
                   mart = hsmart)
seqs=getSequence(id=top_gene_names, type="entrezgene_id", seqType="gene_flank", upstream=1000, mart=hsmart)
seqs
getMotifsSeq <- function(seqs, k = 6) {
  mymotifs <- list()
  seqsvec <- unlist(strsplit(as.character(seqs), ""))
  for (i in 1:(length(seqsvec) - k + 1)) {
    mot <- paste(seqsvec[i:(i + k - 1)], collapse = "")
    if (mot %in% names(mymotifs)) {
      mymotifs[[mot]] <- mymotifs[[mot]] + 1
    } else {
      mymotifs[[mot]] <- 1
    }
  }
  return(mymotifs)
}
a=getMotifsSeq(seqs)
random_genes <- topTable(fit2, adjust = "fdr", number = 1000)
random_genes_names= rownames(random_genes)
random_genes_names
promoters_random <- getBM(attributes = c("ensembl_gene_id", "entrezgene_id", "hgnc_symbol"),
                          filters = "entrezgene_id",
                          values =random_genes_names,
                          mart = hsmart)
promoters_random
seq_random=getSequence(id=random_genes_names, type="entrezgene_id", seqType="gene_flank", upstream=1000, mart=hsmart)
seq_random
getMotifsSeq <- function(seq_random, k = 6) {
  mymotifs_random <- list()
  seq_randomvec <- unlist(strsplit(as.character(seq_random), ""))
  for (i in 1:(length(seq_randomvec) - k + 1)) {
    mot <- paste(seq_randomvec[i:(i + k - 1)], collapse = "")
    if (mot %in% names( mymotifs_random)) {
      mymotifs_random[[mot]] <- mymotifs_random[[mot]] + 1
    } else {
      mymotifs_random[[mot]] <- 1
    }
  }
  return( mymotifs_random)
}
b=getMotifsSeq(seq_random)

motifsStatistics <- function(mot, foreground, background) {
  k <- foreground[[mot]]
  totalfor <- sum(unlist(foreground))
  k.back <- sum(unlist(background[[mot]])) 
  totalback <- sum(unlist(background))
  
  print(paste("k:", k, "totalfor:", totalfor, "k.back:", k.back, "totalback:", totalback))
  
  if (!is.numeric(k) || !is.numeric(totalfor) || !is.numeric(k.back) || !is.numeric(totalback)) {
    stop("One of the variables is not numeric.")
  }
  
  pvalue <- phyper(q = k - 1, m = k.back, n = totalback - k.back, k = totalfor, lower.tail = FALSE)
  
  print(paste('motif', mot, 'exists', k, 'times in foreground', k.back, 'times in background'))
  return(pvalue)
}
pvalues <- lapply(names(a), motifsStatistics, foreground = a, background = b)
names(pvalues) <- names(a)
sort(unlist(pvalues))
hamming_distance <- function(str1, str2) {
  if (nchar(str1) != nchar(str2)) {
    stop('strings must be of equal length')
  }
  chars1 <- strsplit(str1, split = "")[[1]]
  chars2 <- strsplit(str2, split = "")[[1]]
  return(sum(chars1 != chars2))
}
unique_motifs <- unique(c(names(a), names(b)))

getApproximateMatches <- function(mot, allmotifs ,k = 2) {
  goodMotifs <- c()
  for (m in names(allmotifs)) {
    d <- hamming_distance(mot, m)
    if (d <= k ) {
      goodMotifs <- c(goodMotifs, rep(m, allmotifs[[m]])))
    }
  }
}
return(goodMotifs)
}


candidates <- getApproximateMatches("GGCCGC",a, k = 2)
create_count_matrix <- function(seqs) {
  seqs <- toupper(seqs) 
  seq_length <- nchar(seqs[1])
  count_matrix <- matrix(0, nrow = 4, ncol = seq_length, dimnames = list(c("A", "C", "G", "T"), 1:seq_length))
  for (seq in seqs) {
    chars <- strsplit(seq, split = "")[[1]]
    for (i in 1:seq_length) {
      if (chars[i] %in% c("A", "C", "G", "T")) {
        count_matrix[chars[i], i] <- count_matrix[chars[i], i] + 1
      }
    }
  }
  return(count_matrix)
}
create_pwm <- function(count_matrix) {
  column_sums <- colSums(count_matrix)
  freq_matrix <- sweep(count_matrix, 2, column_sums, "/")
  background_freq <- rep(0.25, 4)
  pwm <- log2(sweep(freq_matrix, 1, background_freq, "/"))
  pwm[is.infinite(pwm)] <- -10
  return(pwm)
}
create_freq_pwm <- function(count_matrix) {
  column_sums <- colSums(count_matrix)
  freq_matrix <- sweep(count_matrix, 2, column_sums, "/")
  return(freq_matrix)
}
count_matrix <- create_count_matrix(candidates)
freq_matrix <- create_freq_pwm(count_matrix)
pwm <- create_pwm(count_matrix)
print(count_matrix)
print(freq_matrix)
print(pwm)

library(ggplot2)
library(ggseqlogo)
ggseqlogo(freq_matrix)


