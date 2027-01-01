
dt_path <- "D:/PPI_network_analysis/DB_Parsers/BioGrid/BIOGRID-ALL-5.0.259.tab3.txt"
input_path <- "D:/PPI_network_analysis/DB_Parsers/BioGrid/"
output_dir <- "D:/PPI_network_analysis/Processed_DBs/"


processFile <- function(filepath) {
  con <- file(filepath, "r")

  saved_lines <- c()
  while ( TRUE ) {
    line <- readLines(con, n = 1)
    if ( length(line) == 0 ) {
      break
    }

    line_split <- strsplit(line, "\t")[[1]]
    if(all(line_split[c(16,17)] == "9606")){
        write.table(data.frame(line_split[2], line_split[3], line_split[19]), 
                    file = paste0(input_path, "parsed_biogrid.txt"),
                    append = TRUE, sep = "\t", col.names = FALSE, row.names = FALSE)
    }
  }
  close(con)
}
processFile(dt_path)

biogrid_db <- read.table(paste0(input_path, "parsed_biogrid.txt"))
unique_ids <- unique(c(as.character(biogrid_db$V1), as.character(biogrid_db$V2)))

uniprot_dt <- AnnotationDbi::select(org.Hs.eg.db, keys = unique_ids, 
                                    columns = "UNIPROT", keytype = "ENTREZID")

uniprot_mapping <- as.data.frame(readRDS("D:/PPI_network_analysis/DB_Parsers/Uniprot_mapping_proc.rds"))


unique_ids <- unique(c(biogrid_db$V1, biogrid_db$V2))

sum(unique_ids %in% uniprot_mapping$V3)

uniprot_mapping_filt <- uniprot_mapping[uniprot_mapping$V3 %in% unique_ids &
                                            uniprot_mapping$V2 == "GeneID",]


found_info <- sapply(unique_ids, function(x){
    found_ids <- unique(uniprot_mapping_filt$V1[uniprot_mapping_filt$V3 == x])
    found_ids <- found_ids[found_ids != ""]
    if(length(found_ids) == 0){return(NA)}
    
    keep_uni <- nchar(found_ids) == 6
    if(any(keep_uni)){
        return(paste0(found_ids[keep_uni], collapse = ";"))
    } else{
        return(paste0(found_ids, collapse = ";"))
    }
})

names(found_info) <- as.character(unique_ids)



biogrid_unis <- data.frame("V1" = found_info[as.character(biogrid_db$V1)],
                            "V2" = found_info[as.character(biogrid_db$V2)])

found_ids <- !is.na(biogrid_unis$V1) & !is.na(biogrid_unis$V2)

database_found_links <- biogrid_unis[found_ids,]

database_found_links <- apply(database_found_links, 1 , function(prot_link){
    expand.grid(strsplit(prot_link, ";"))
})

database_found_links <- data.table::rbindlist(database_found_links)

database_found_links <- database_found_links[database_found_links$V1 != "NA" & 
                                                 database_found_links$V2 != "NA",]

database_found_links <- igraph::graph_from_edgelist(as.matrix(database_found_links), directed = FALSE)
database_found_links <- igraph::simplify(database_found_links)
database_found_links <- igraph::as_edgelist(database_found_links)

write.table(database_found_links, paste0(output_dir, "parsed_biogrid_full.tsv"),
            sep = "\t", col.names = TRUE, row.names = FALSE)
