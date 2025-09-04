library(rtracklayer)
library(GenomicRanges)

# Funzione principale per calcolare il segnale di acetilazione
calculate_acetylation_signal <- function(bigwig_path, chrom, start, end) {
  # Creazione dell'oggetto GRanges per la regione di interesse
  region_gr <- GRanges(seqnames = chrom,
                       ranges = IRanges(start = start, end = end))
  
  tryCatch({
    # Importazione del segnale dalla regione specificata
    signal_data <- import(bigwig_path, which = region_gr)
    
    # Se non ci sono dati nella regione
    if (length(signal_data) == 0) {
      return(0)  # Ritorna 0 invece di NA per evitare problemi nei confronti
    }
    
    # Calcolo del segnale medio normalizzato per la lunghezza della regione
    total_signal <- sum(signal_data$score)
    region_length <- end - start + 1
    normalized_signal <- total_signal / region_length
    
    return(normalized_signal)
  }, error = function(e) {
    message(paste("Errore nel processare il file:", bigwig_path))
    message(paste("Dettaglio errore:", e$message))
    return(NA)
  })
}

# Funzione per costruire la tabella dei risultati per un promotore
build_promoter_signal_table <- function(promoter_name, chrom, start, end, bigwig_files, cell_lines) {
  # Verifica che i file e le linee cellulari corrispondano
  if (length(bigwig_files) != length(cell_lines)) {
    stop("Il numero di file bigWig e linee cellulari deve essere uguale")
  }
  
  # Calcola il segnale per ogni file
  signals <- sapply(bigwig_files, function(bw_file) {
    calculate_acetylation_signal(bw_file, chrom, start, end)
  })
  
  # Crea il dataframe dei risultati
  results <- data.frame(
    Promoter = promoter_name,
    Cell_line = cell_lines,
    Mean_signal = signals,
    stringsAsFactors = FALSE
  )
  
  return(results)
}

# Esempio di utilizzo per CGAS e STING1
# Definisci i percorsi dei file BigWig (esempio)
bigwig_files <- c(
  "C:/Users/Davide/Desktop/Lavoro/3AcMet/ENCFF950KYQ.bigWig", #A549
  "C:/Users/Davide/Desktop/Lavoro/3AcMet/ENCFF225QAB.bigWig"  #HCT116
)

# ,
# "path/to/LNCaP_H3K27ac.bw",
# "path/to/Caco2_H3K27ac.bw"


#cell_lines <- c("A549", "HCT116", "LNCaP", "Caco-2")
cell_lines <- c("A549", "HCT116")

# Calcola per il promotore di CGAS
cgas_results <- build_promoter_signal_table(
  "CGAS", "chr6", 73450297, 73452797, 
  bigwig_files, cell_lines
)

# Calcola per il promotore di STING1
sting_results <- build_promoter_signal_table(
  "STING1", "chr5", 139480935, 139483435, 
  bigwig_files, cell_lines
)

# Combina i risultati
final_results <- rbind(cgas_results, sting_results)
print(final_results)
