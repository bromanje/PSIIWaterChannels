#### aln_clean Function

dat = psbC.aln.euk
prot = "psbc_"
aa_n = 1077
tree = psbC.tree.euk
win = as.numeric(psbc.window.euk)

aln_clean <- function(dat,prot,aa_n,tree, win){
  
  
  dat.aln <- matrix(dat, ncol = 2, byrow = TRUE) %>%
    as.data.frame() %>%
    dplyr::rename(sample = V1) %>%
    mutate(sample = str_remove(sample, ">")) %>%
    separate(V2, into = paste0(prot, 1:aa_n), sep = 1:aa_n) %>% 
    mutate_if(is.character, as.factor) %>%
    mutate_at('sample',as.character)
  
  # tree$tip.label == dat.aln$sample
  
  # which(!(tree$tip.label %in% dat.aln$sample))
  # which(!(dat.aln$sample %in% tree$tip.label))
  # dat.aln$sample == tree$tip.label 
  ###psbP,Q, and W have text flaws with sample. they need to be edited to remove "-" to "_" and other things
  dat.aln <- dat.aln %>% mutate(sample =  gsub("-", "_", sample, fixed =TRUE),
                                sample = gsub(",","_", sample, fixed =TRUE),
                                sample = gsub(":","_", sample, fixed =TRUE)) #THis is a start.. what else
  
  dat.aln <- dat.aln %>% mutate(sample = gsub(",","_", sample))
  dat.aln <- dat.aln %>% mutate(sample = gsub(":","_", sample))
  dat.aln <- dat.aln %>% mutate(sample = gsub("[()]","_", sample))
  dat.aln <- dat.aln %>% mutate(sample = gsub("\\[|]","_", sample))
  dat.aln <- dat.aln %>% mutate(sample = gsub("'","_", sample))
  dat.aln <- dat.aln %>% mutate(sample = gsub(" ","_", sample))
  dat.aln <- dat.aln %>% mutate(sample = gsub(" ","_", sample))
  dat.aln <- dat.aln %>% mutate(sample = gsub("=","_", sample))
  # dat.aln <- dat.aln %>% mutate(sample = gsub("\\.","_", sample))
  

  dat.aln <- dat.aln[match(tree$tip.label, dat.aln$sample),] ## I believe this sorts my aln data such that it matches the tree data in order.
  
  tree$tip.label %in% dat.aln$sample
  dat.aln$sample %in% tree$tip.label
  
  dput(head(dat.aln$sample))
  dput(head(tree$tip.label))
  #row.names(dat.aln) <- tree$tip.label
  
  dat.aln.sub <-dat.aln %>%  dplyr::select(1,any_of(win+1)) ##This is to select the AA sites that I am interested in. window is a vector of aa numbers
  dat.aln.sub2 <- na.omit(dat.aln.sub)
  row.names(dat.aln.sub2) <- dat.aln.sub2[,1] ## this sets the species to row names
  dat.aln.sub <- dat.aln.sub2[,-1]
  dat.aln.sub <- as.data.frame(dat.aln.sub)
  dat.aln.sub
}
