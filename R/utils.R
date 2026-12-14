normalize_date <- function(x) {
  # year only -> yyyy-01-01
  x <- ifelse(grepl("^\\d{4}$", x), paste0(x, "-01-01"), x)
  
  # year-month only -> yyyy-mm-01
  x <- ifelse(grepl("^\\d{4}-\\d{2}$", x), paste0(x, "-01"), x)
  
  x_edit <- as.POSIXct(x, format="%Y-%m-%d", tz="UTC")
  
  return(x_edit)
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
      
      final_frame[[1]] <- aa_longest
      
      min_orf <- nchar(aa_longest)
    }
  }
  return(final_frame[[1]])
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
  virus_seqset <- DNAStringSet(sequences[real_seqs])
  names(virus_seqset) <- headers[real_seqs]
  return(virus_seqset)
}

predict_antigenicity <- function(sample_AA, header, vax_strain, cir_strain, type, date1){
  temp_in <- tempfile(fileext = ".fasta")
  temp_out <- tempfile(fileext = ".fasta")
  names(sample_AA) <- header
  
  
  writeXStringSet(c(sample_AA,vax_strain,cir_strain), temp_in)
  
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
  
  aln <- readAAStringSet(temp_out) |> 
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
    mostdiverge_epitope <- names(which.max(sapply(names(idx_sub), function(g) {length(idx_sub[[g]]) / length(epitope[[g]])})))
    Pepitope <- length(idx_sub[[mostdiverge_epitope]])/length(epitope[[mostdiverge_epitope]])    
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
  
  list_name <- strsplit(colnames(aln_df),"\\|")
  
  for (v in list_name) {
    
    if (length(v) ==1) {
      vec_idx <- c(vec_idx,idx)
      vec_date <- c(vec_date, as.character(date1))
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

compute_mismatches <- function(aligned,virus) {
  user_input <- strsplit(as.character(aligned[[virus]]),"")[[1]]
  vaccine <- strsplit(as.character(aligned[["Selected vaccine"]]),"")[[1]]
  vax_pos <- cumsum(vaccine != "-")
  changes <- vaccine[vaccine != user_input]
  if (length(changes) == 0){
    return("All amino acids identical")
  }
  paste0(vaccine[vaccine != user_input], vax_pos[vaccine != user_input], user_input[vaccine != user_input], collapse = ", ")
}

compute_mismatch_loc <- function(aligned,virus,subtype) {
  if (subtype == "H1N1") {
    A<-c(141,142,143,162,163,171,172,173,174,177,180)#Technically Sa; Or 141:143,171:180
    B<-c(170,173,185,186,190,202,206,210,211,212)#Technically Sb; Or 170:173,202:212
    C<-c(186,187,188,189,190,220,222,223,224,225,237,252,253,255,256,257)#Technically Ca1; shifted by +17 in accordance to Meng et al from c(169, 170, 171, 172, 173,203,205,206,207,208,220,235,236,238,239,240)
    D<-c(137,138,141,151,154,156,157,158,159,200,222,238)#Technically Ca2; Or 151:159,238
    E<-c(90:94)#Technically Cb; shifted from 73:77 in accordance to Meng et al by +17
  } else if (subtype  == "H3N2") {
    A <- c(122,128,44,96,57,124,129,45,102,59,126,155,46,103,62,130,156,47,117,63,131,157,48,121,67)#Epitope A
    B <- c(132,158,50,167,75,133,159,51,170,78,135,160,53,171,80,137,163,54,172,81,138,165,273,173,82)#Epitope B
    C <- c(140,186,275,174,83,142,187,276,175,86,143,188,278,176,87,144,189,279,177,88,145,190,280,179,91)#Epitope C
    D <- c(146,192,294,182,92,150,193,297,201,94,152,194,299,203,109,168,196,300,207,260,197,304,208,261)#Epitope D
    E <- c(198,305,209,262,307,212,265,308,213,309,214,310,215,311,216,312,217,218,219,226,227,228,229,230,238,240,242,244,246,247,248)#Epitope E
  } else {
    A <- c(121,122,123,125,126,134,135,136,137,139,141,142,144,146,147,148,149,150,151,155,157,177)
    B <- c(127,129,133,160,161,162,163,164,165,166,168,172,174,196,197,198,199,200,202,203,204,206,207,208,209)
    C <- c(34,35,36,37,38,39,40,289,291,292,293,294,309,315,317,318,320,321,323,324,325,326,327)
    D <- c(93,101,102,116,120,176,179,180,182,183,184,185,186,187,188,190,212,214,218,219,220,223,224,225,226,227,228,229,230,233,242,243,244,245,246,254,255,256,257,258)
    E <- c(42,44,48,56,58,59,63,71,73,75,77,78,79,80,83,84,85,88,89,91,108,273,276,277,280)
  }
  
  user_input <- strsplit(as.character(aligned[[virus]]),"")[[1]]
  vaccine <- strsplit(as.character(aligned[["Selected vaccine"]]),"")[[1]]
  vax_pos <- cumsum(vaccine != "-")
  changes <- (vaccine != user_input) & (vaccine != "-") & (user_input != "-")
  mismatch_posit <- vax_pos[changes]
  vax_posaa <- vaccine[changes]
  user_posaa <- user_input[changes]
  epitopes <- sapply(mismatch_posit, function(p) {
    if (p %in% A) return ("A")
    if (p %in% B) return ("B")
    if (p %in% C) return ("C")
    if (p %in% D) return ("D")
    if (p %in% E) return ("E")
    return ("Other")
  })
  mutation_asStrings <- paste0(vax_posaa,mismatch_posit,user_posaa)
  mutations_list <- list()
  for (epitope in c("A","B","C","D","E","Other")) {
    epitope_mutations <- mutation_asStrings[epitopes == epitope]
    if (length(epitope_mutations) > 0) {
      mutations_list <- c(mutations_list, paste0("Mutations at epitope ", epitope, ": ", paste(epitope_mutations, collapse = ", ")))
    }
  }
  paste(mutations_list, collapse = "\n")
}
