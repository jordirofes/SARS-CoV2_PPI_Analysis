dt_path <- "D:/PPI_network_analysis/DB_Parsers/IntActDB/intact.txt"
input_dir <- "D:/PPI_network_analysis/DB_Parsers/IntActDB/"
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
    if(all(grepl("9606", line_split[c(10,11)]))){
        write.table(data.frame(line_split[1], line_split[2], line_split[15]), 
                    file = paste0(output_dir,"parsed_intact.txt"),
                    append = TRUE, sep = "\t", col.names = FALSE, row.names = FALSE)
    }
  }
  close(con)
}
processFile(dt_path)

dt_intact <- read.table(paste0(input_dir, "parsed_intact.txt"), sep = "\t", header = FALSE)

int_act_1 <- grepl(pattern = "intact:EBI-", x = dt_intact$V1)
int_act_2 <- grepl(pattern = "intact:EBI-", x = dt_intact$V2)
dt_intact <- dt_intact[!(int_act_1 | int_act_2),]

dt_intact$V1 <- gsub(pattern = ".*:", x = dt_intact$V1, replacement = "")
dt_intact$V2 <- gsub(pattern = ".*:", x = dt_intact$V2, replacement = "")

dt_intact$V1 <- gsub(pattern = "-.*", x = dt_intact$V1, replacement = "")
dt_intact$V2 <- gsub(pattern = "-.*", x = dt_intact$V2, replacement = "")

dt_intact$V3 <- as.numeric(gsub(pattern = ".*:", x = dt_intact$V3, replacement = ""))
# int_act <- union(int_act_1, int_act_2)
# writeLines(int_act, con = "./test_intact_db.txt", sep = " ")


dt_intact_50 <- dt_intact[dt_intact$V3 >= 0.5,]
dt_intact_70 <- dt_intact[dt_intact$V3 >= 0.7,]

write.table(dt_intact[1:2], file = paste0(output_dir, "IntAct_00_DB.txt"),
            sep = "\t", row.names = FALSE, col.names = FALSE)
write.table(dt_intact_50[1:2], file = paste0(output_dir, "IntAct_50_DB.txt"),
            sep = "\t", row.names = FALSE, col.names = FALSE)
write.table(dt_intact_70[1:2], file = paste0(output_dir, "IntAct_70_DB.txt"),
            sep = "\t", row.names = FALSE, col.names = FALSE)
