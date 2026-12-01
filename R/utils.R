normalize_date <- function(x) {
  # year only -> yyyy-01-01
  x <- ifelse(grepl("^\\d{4}$", x), paste0(x, "-01-01"), x)
  
  # year-month only -> yyyy-mm-01
  x <- ifelse(grepl("^\\d{4}-\\d{2}$", x), paste0(x, "-01"), x)
  
  x_edit <- as.POSIXct(x, format="%Y-%m-%d", tz="UTC")
  
  return(x_edit)
}

read_multifasta <- function(path) {
  lines <- readLines(path, warn=FALSE)
  lines <- lines[nzchar(trimws(lines))]
  isa_header <- startsWith(lines,">")
  greppedheaders <- cumsum(isa_header)
  sequences <- tapply(lines[!isa_header], greppedheaders[!isa_header],paste0,collapse="")
  headers <- lines[isa_header] |>
    sub("^>","",x=_) |>
    gsub("\\s+","_",x=_) |>
    gsub("\\|+","_",x=_) |> 
    make.unique(sep="_")
  real_seqs <- nzchar(sequences) & !grepl("[^ATGCRYSWKMBDHVNatgcryswkmbdhvn]", sequences)
  seq_heads <- list(headers = headers, real_seqs = real_seqs)
  virus_seqset <- DNAStringSet(seq_heads[real_seqs])
  names(virus_seqset) <- seq_heads$headers
  return(virus_seqset)
}


get_fasta_headers <- function(path) {
  lines <- readLines(path, warn = FALSE)
  headers <- lines[startsWith(lines,">")]
  setNames(headers, headers)
  years <- rep(NA_character_, length(headers))
  for (i in 1:length(headers)) {
    splitheader <- unlist(str_split(headers[i], "/"))
    if (length(splitheader) >= 5){
      years[i] <- paste0(unlist(str_split(splitheader[5], "\\)"))[1], ")")
    } else {
      years[i] <- NA_character_
    }
  }
  names(years)<- headers
  return(list(headers=headers, years=years))
}


translate_AA <- function(X){
  
  ss <- list(translate(subseq(X,1),if.fuzzy.codon = "X"),
             translate(subseq(X,2),if.fuzzy.codon = "X"),
             translate(subseq(X,3),if.fuzzy.codon = "X"),
             translate(subseq(reverseComplement(X),1),if.fuzzy.codon = "X"),
             translate(subseq(reverseComplement(X),2),if.fuzzy.codon = "X"),
             translate(subseq(reverseComplement(X),3),if.fuzzy.codon = "X"))
  
  min_orf <- 0
  final_frame <- list()
  for (t in ss) {
    
    aa_split <- unlist(strsplit(as.character(t), "\\*"))
    aa_longest_idx <- aa_split |> nchar() |> which.max()
    aa_longest <- aa_split[aa_longest_idx] |> AAStringSet()
    print(nchar(aa_longest))
    if (nchar(aa_longest) > min_orf) {
      
      names(aa_longest) <- "sample"
      final_frame[[1]] <- aa_longest
      
      min_orf <- nchar(aa_longest)
    }
  }
  return(final_frame[[1]])
}
