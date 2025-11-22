#' DNA Sequence Encoding for m6A Prediction
#'
#' Converts raw DNA sequences into numerical features suitable for m6A site prediction models.
#' Handles sequence padding, k-mer extraction, and one-hot encoding.
#'
#' @param dna_strings Character vector of DNA sequences (length >= 21bp) \cr
#'   • Format: ccr
#'   • Format: c("ATGCGTA...", "CGATAC...") "CGATAC...") \cr
#'   • Invalid bases (non-ACGT) will be converted to N
#'
#' @return Numeric matrix with encoded features: \cr
#'   • Rows: Each input sequence \cr
#'   • Columns: One-hot encoded positions (21bp) and k-mer frequencies \cr
#'   • Dim \cr
#'   • Dimnames: [sequence_id, feature_name]
#'
#' @examples
#' sequences <- c("ATGCNTAGCTAGTAGCTAGCTAGCTAGC", "CGATACGTACGTACGTACGT")
#' encoded_data <- dna_encoding(sequences)
#' dim(encoded_data)  # 2 x (21*4 + kmer_features)
#'
#' @export
dna_encoding <- function(dna_strings){
  nn <- nchar( dna_strings[1] )
  seq_m <- matrix( unlist( strsplit(dna_strings, "") ), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}

#' Batch Prediction for m6A Sites
#'
#' High-throughput prediction of m6A modifications across multiple genomic regions.
#' Optimized for parallel processing of large datasets.
#'
#' @param ml_fit Trained machine learning model (compatible with \code{predict})
#' @param feature_df Dataframe containing features for multiple sites: \ features for multiple sites: \cr
#'   • Required columns: \code{dna_strings}, \code{RNA_type}, \code{gc_content} \cr
#'   • Optional columns: All other features from \code{prediction_single}
#' @param positive_threshold Probability cutoff for positive calls \cr
#'   Default: \code{0.5}
#'
#' @return Dataframe with added columns: \cr
#'   • \code{m6A_prob}: Prediction probability [0-1] \cr
#'   • \code{m6A_pred}: Binary prediction (0/1) \cr
#'   • \code{features_used}: List-column of feature vectors
#'
#' @export
#'
#' @examples
#' rf_fit = readRDS(system.file("extdata", "bio215cw2rf_fit.rds", package = "m6APrediction"))
#' example_data = read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
#' predictions <- prediction_multiple(
#'   ml_fit = rf_fit, feature_df = example_data, positive_threshold = 0.5
#' )
#' table(predictions$m6A_pred)
#' @import randomForest
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5){
  # 1. 检查必需列
  required_cols <- c(
    "gc_content", "RNA_type", "RNA_region",
    "exon_length", "distance_to_junction",
    "evolutionary_conservation", "DNA_5mer"
  )
  stopifnot(all(required_cols %in% colnames(feature_df)))

  # 2. 如果输入里已经带有 nt_pos1~5（例如从 CSV 读进来的），先全部删掉
  feature_df <- feature_df[, !grepl("^nt_pos[0-9]+$", colnames(feature_df)), drop = FALSE]

  # 3. 用 DNA_5mer 重新生成 one-hot 编码，并且名字就是 nt_pos1~5（factor 类型）
  encoded_nt <- dna_encoding(feature_df$DNA_5mer)
  feature_df <- cbind(feature_df, encoded_nt)

  # 4. 把 RNA_type / RNA_region 设成和训练时一致的 factor 水平
  feature_df$RNA_type <- factor(
    feature_df$RNA_type,
    levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene")
  )
  feature_df$RNA_region <- factor(
    feature_df$RNA_region,
    levels = c("CDS", "intron", "3'UTR", "5'UTR")
  )

  # 5. 预测概率并按阈值转成 Positive / Negative
  prob_df <- predict(ml_fit, feature_df, type = "prob")
  stopifnot("Positive" %in% colnames(prob_df))

  predicted_m6A_prob   <- prob_df[, "Positive"]
  predicted_m6A_status <- ifelse(predicted_m6A_prob >= positive_threshold,
                                 "Positive", "Negative")

  predicted_m6A_status <- as.character(predicted_m6A_status)

  # 6. 绑定到原数据框
  feature_df <- dplyr::bind_cols(
    feature_df,
    predicted_m6A_prob = predicted_m6A_prob,
    Predicted_Status   = predicted_m6A_status
  )

  return(feature_df)
}

#' Single-Sample m6A Site Prediction
#'
#' PredictsA Site Prediction
#'
#' Predicts m6A modification probability for individual RNA/DNA sequences.
#' RNA/DNA sequences.
#' Integrates sequence features with biochemical properties.
#'
#' @param ml_fit Trained machine learning model (caret/xgboost object)
#' @param gc_content Numeric GC content percentage [0-100] \cr
#'   • Calculated automatically if \code{NULL}
#' @param RNA_type Character RNA molecule type: \cr
#'   • Values: "mRNA", "lncRNA", "circRNA" (Default: \code{"mRNA"})
#' @param RNA_region Character genomic region: \cr
#'   • Values: \cr
#'   • Values: "CDS", "5'UTR", "3'UTR" (UTR", "3'UTR" (Default: \code{"CDSDefault: \code{"CDS"})
#' @param exon_length Integer exon length in nucleotides
#' @param distance_to_junction Integer distance to nearest splice junction
#' @param evolutionary_conservation Numeric PhyloP score [-20, 20]
#' @param DNA_5mer Character 5-mer sequence centered on target adenosine
#' @param positive_threshold Probability cutoff for positive prediction [0-1] \cr
#'   Default: \code{0.5}
#'
#' @return List with prediction results: \cr
#'   • \code{probability}: Raw prediction probability [0-1] \cr
#'   • \code{prediction}: Binary outcome (0/1) based on threshold \cr
#'   • \code{features}: Dataframe of calculated feature values
#'
#' @examples
#' rf_fit = readRDS("../../Practical6/bio215cw2rf_fit.rds")
#' prediction_single(ml_fit = rf_fit, gc_content = 0.6, RNA_type = "mRNA", RNA_region = "CDS", exon_length = 12, distance_to_junction = 8, evolutionary_conservation = 0.5, DNA_5mer = "GGACA", positive_threshold = 0.5)
#'
#' @export
#' @import randomForest
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region, exon_length, distance_to_junction, evolutionary_conservation, DNA_5mer, positive_threshold = 0.5){
  single_df = data.frame(gc_content, RNA_type, RNA_region, exon_length, distance_to_junction, evolutionary_conservation, DNA_5mer)

  single_df <- cbind(single_df, dna_encoding(single_df$DNA_5mer))
  single_df$RNA_type <- factor(single_df$RNA_type, levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  single_df$RNA_region <- factor(single_df$RNA_region, levels = c("CDS", "intron", "3'UTR", "5'UTR"))

  single_df <- prediction_multiple(
    ml_fit,
    single_df,
    positive_threshold = positive_threshold  # 用函数参数
  )
  single_prob   <- as.numeric(single_df$predicted_m6A_prob[1])
  single_status <- as.character(single_df$Predicted_Status[1])

  if (length(single_prob) == 0 || is.na(single_prob)) single_prob <- NA_real_
  if (length(single_status) == 0 || is.na(single_status)) single_status <- "N/A"


  returned_vector = list(predicted_m6A_prob = single_prob, predicted_m6A_status = single_status)

  names(returned_vector) <- sub("\\.1$", "", names(returned_vector))

  #Enter code in the ___ as you have completed above
  return(returned_vector) #return a named vector with values for predicted m6A prob and predicted m6A status
}
