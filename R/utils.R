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
      
      names(aa_longest) <- header
      final_frame[[1]] <- aa_longest
      
      min_orf <- nchar(aa_longest)
    }
  }
  return(final_frame[[1]])
}

predict_antigenicity <- function(sample_AA, header, vax_strain, cir_strain){
  temp_in <- "result/tmp/temp_seqs.fasta"
  temp_out <- "result/tmp/aligned.fasta"
  sample_AA <- translate_AA(readDNAStringSet("result/consensus/draft_segment_4.fasta"))
  
  # Target
  if (identical(input$vaxtype, "1")) {
    req(input$vax_fastafiles)
    vaccine_strain <- readAAStringSet(input$vax_fastafiles$datapath) [1]
  }else {
    vax_id <- input$vaccine_strain
    vacx <- readAAStringSet(paste0("data/02_vaccine_strain/",type,".fasta"))
    vax_id_clean <- sub("^>", "", vax_id)
    vaccine_strain <- vacx[vax_id_clean]
  }
  names(vaccine_strain) <- "reference"
  
  # Circulating strain
  cir_strain <- readAAStringSet(paste0("data/04_circulating_strain/",type,".fasta"))
  cir_strain <- cir_strain[sample(length(cir_strain), 100)]
  
  writeXStringSet(c(sample_AA,vaccine_strain,cir_strain), temp_in)
  
  muscle_status <- system2(
    "conda",
    args = c(
      "run", "--no-capture-output", "-n", "antigenicity_profile",
      "muscle", "-align", temp_in, "-output", temp_out
    ),
    stdout = TRUE,
    stderr = TRUE
  )
  #Only use this if muscle isn't working again
  #message("muscle status: ", attr(muscle_status, "status"))
  #message("muscle output:\n", paste(muscle_status, collapse = "\n"))
  
  if (!file.exists(temp_out)) {
    stop("MUSCLE did not produce aligned.fasta, check logs above.")
  }
  
  aln <- readAAStringSet("result/tmp/aligned.fasta") |> 
    as.matrix() |> 
    t() |> 
    as.data.frame()
  
  aln_filtered <- aln[aln$reference != "-",]
  aln_df <- aln_filtered[ , names(aln_filtered) != "reference"]
  
  ###
  if (type == "H1N1") {
    epitope <- H1N1_idx
  } else if(type == "H3N2"){
    epitope <- H3N2_idx
  } else{
    epitope <- VIC_idx
  }
  
  ###
  count_epitope_l <- list()
  epitope_idx_l <- list()
  cnt_ <- 1
  Ve <- c()
  
  for (k in colnames(aln_df)) {
    
    aln_tmp <- aln_filtered[unlist(epitope),c(k,"reference")]
    score <- ifelse(aln_tmp[,1] == aln_tmp[,2],0,1) 
    epi_idx <- aln_tmp[score == 1,] |> rownames() |> as.numeric()
    
    ###
    idx_sub <- epitope
    for (g in names(epitope)) {
      idx_sub[[g]] <- intersect(idx_sub[[g]],epi_idx)
    }
    
    datEpi <- sapply(idx_sub, length) |> as.data.frame()
    colnames(datEpi) <- "mutations"
    datEpi$epitopes <- rownames(datEpi)
    
    count_epitope_l[[cnt_]] <- datEpi
    epitope_idx_l[[cnt_]] <- idx_sub
    
    
    ##############################################################################
    # The simple linear model for antigenicity prediction
    # You might want to refine model later
    ##############################################################################
    mostdiverge_epitope <- names(which.max(sapply(idx_sub, length)))
    Pepitope <- sum(score)/length(epitope[[mostdiverge_epitope]])    
    if (type == "H1N1") {
      E <- -1.19*Pepitope+0.53
      
    }  else if(type == "H3N2"){
      E <- -2.47*Pepitope+0.47
      
    } else if(type == "VIC"){
      E <- -0.86*Pepitope+0.68
      
    }
    
    Ve <- c(Ve,E)
    cnt_ <- cnt_ + 1
    
  }
  

  idx <- 1
  
  vec_idx <- c()
  vec_date <- c()
  vec_id <- c()
  vec_clade <- c()
  
  for (v in list_name) {
    
    if (length(v) ==1) {
      vec_idx <- c(vec_idx,idx)
      vec_date <- c(vec_date, as.character(input$date1))
      vec_id <- c(vec_id,v[1])
      vec_clade <- c(vec_clade,"unassigned")
      
    } else{
      if (nchar(v[3]) == 0) {
        print("pass")
      }else {
        vec_idx <- c(vec_idx,idx)
        vec_date <- c(vec_date,v[3])
        vec_id <- c(vec_id,v[1])
        vec_clade <- c(vec_clade,v[2])
        
      }
    }
    
    idx <- idx + 1
  }
  
  
  df_final <- data.frame(date=normalize_date(vec_date),E=Ve[vec_idx],type=paste0(vec_id,"|",vec_clade))
  
  count_epitope_filtered <- count_epitope_l[vec_idx]
  names(count_epitope_filtered) <- paste0(vec_id,"|",vec_clade)
  
  epitope_idx_filtered <- epitope_idx_l[vec_idx]
  names(epitope_idx_filtered) <- paste0(vec_id,"|",vec_clade)
  
  result <- list(ant=df_final,ecount=count_epitope_filtered,epi=epitope_idx_filtered)
}
