install.packages("httr2")
install.packages("httr")      
library(httr2)
library(httr)
library(tibble)
library(dplyr)
library(purrr)
install.packages("dplyr")
install.packages("stringr")
install.packages("tidyr")
install.packages("readr")



get_allele_freq <- function(gene = "CYP2C9") {
    
    req <- paste0("https://api.cpicpgx.org/v1/allele?genesymbol=eq.", gene)

    response <- request(req) |>
      req_headers(Accept = "text/csv") |>
      req_perform()

    # read the response as text and then convert to a data frame
    response_text <- response |> resp_body_string()
    dat <- read.csv(text = response_text)

    # extract frequency for each population
    tbl <- dat$frequency |> stringr::str_split(",") |>
        lapply(function(x) {
            stringr::str_split(x, ":")
        }) |>
        lapply(function(x) {
            tibble::tibble(population = sapply(x, function(y) y[1]),
                       frequency = as.numeric(sapply(x, function(y) y[2])))
        }) |>
        lapply(function(x) {
            x |> dplyr::mutate(population = stringr::str_match(population, '"(.*)"')[, 2])
        })

    names(tbl) <- dat$id

    # rotate the data frame to have one row per population and one column per allele
    tbl_rotated <- lapply(tbl, function(x) {
        x |> tidyr::pivot_wider(names_from = population, values_from = frequency)
    })

    # combine the rotated data frames into one and add the allele id as a column
    bind_rows(tbl_rotated, .id = "id") |>
        mutate(id = as.integer(id)) |>
        left_join(dat) |>
        select(Gene = genesymbol, Allele = name, Function = clinicalfunctionalstatus, 
        European, `East Asian`, `Sub-Saharan African`) |>
        arrange(Allele)

}


get_var_by_allele <- function(gene = "CYP2C9") {

    response <- request("https://api.cpicpgx.org/v1/allele_definition?genesymbol=eq.CYP2C19&select=*%2C%20allele_location_value(*%2C%20sequence_location(*))&order=name") |>
      req_perform()

    # read the response as text and then convert to a data frame
    response_text <- response |> resp_body_string()

    # convert json to a data frame
    # Parse JSON
    tbl <- jsonlite::fromJSON(response_text[[1]]) |>
    as_tibble() |>
    tidyr::unnest(
        allele_location_value,
        names_sep = "_"
    ) |>
    tidyr::unnest_wider(
        allele_location_value_sequence_location,
        names_sep = "_"
    ) |>
    filter(matchesreferencesequence == FALSE) |>
    select(Gene = genesymbol, Allele = name, dbSNP = allele_location_value_sequence_location_dbsnpid,
    Position = allele_location_value_sequence_location_position, 
    HGVSg = allele_location_value_sequence_location_chromosomelocation,
    HGVSp = allele_location_value_sequence_location_proteinlocation,
    SV = structuralvariation) |>
    arrange(Allele)

    # reformat with 1 dbSNP per row, listing all alleles that have that dbSNP in a single column
    # include HGVSp and HGVSg as sepatate colums
    tbl |>
        group_by(HGVSg) |>
        summarise(dbSNP = first(dbSNP), Alleles = paste(Allele, collapse = ", "), Gene = first(Gene), HGVSp = first(HGVSp),,
        SV = paste(SV, collapse = ", ")) |>
        arrange(Alleles)
}





query_gnomad <- function(variant_id,
                         dataset = "gnomad_r4") {

  query <- '
  query VariantQuery($variantId: String!, $dataset: DatasetId!) {
    variant(variantId: $variantId, dataset: $dataset) {
      variant_id

      genome {
        populations {
          id
          ac
          an
        }
      }

      exome {
        populations {
          id
          ac
          an
        }
      }
    }
  }
  '

  body <- list(
    query = query,
    variables = list(
      variantId = variant_id,
      dataset = dataset
    )
  )

  body_json <- jsonlite::toJSON(body, auto_unbox = TRUE)

  res <- POST(
    url = "https://gnomad.broadinstitute.org/api",
    body = body_json,
    encode = "raw",
    content_type_json()
  ) |> content(as = "parsed", simplifyVector = TRUE)

  if (is.null(res$data$variant$genome)) {
    return(tibble())
  }

  x <- res |>
  pluck("data", "variant", "genome", "populations") |>
  as_tibble() |>
  select(id, ac, an) |>
  arrange(id) |>
  filter(id %in% c("eas", "nfe", "afr")) |>
    mutate(freq = ac / an)

  return(x)
}


allele_tbl <- get_allele_freq(gene = "CYP2C19")

var_tbl <- get_var_by_allele(gene = "CYP2C19")

# reformat to g.94842866A>G to 10-94842866-A-G
reformat_var_id <- function(chr, var) {
    var |> stringr::str_replace("g\\.", paste0(chr,"-")) |>
        stringr::str_replace(">", "-") |>
        stringr::str_replace(
            "([0-9])([ACGT]+-)",
            "\\1-\\2")
}


var_tbl$`Gnomad ID` <- reformat_var_id("10", var_tbl$HGVSg)
out <- map(var_tbl$`Gnomad ID`, function(v) {

  Sys.sleep(2) # to avoid hitting rate limits
  message("Querying: ", v)

  query_gnomad(v)

}) |> setNames(var_tbl$`Gnomad ID`)

final_df <- bind_rows(out, .id = "variant_id") |>
    select(variant_id, population = id, frequency = freq) |>
    pivot_wider(names_from = population, values_from = frequency) |>
    arrange(variant_id) |>
    full_join(var_tbl, by = c("variant_id" = "Gnomad ID")) |>
    select(Gene, Alleles, dbSNP, HGVSg, HGVSp, SV, European = nfe, `East Asian` = eas, `Sub-Saharan African` = afr) |>
    arrange(Alleles)

readr::write_csv(final_df, "CYP2C19_variant_frequencies.csv")
readr::write_csv(allele_tbl, "CYP2C19_allele_frequencies_from_cpic.csv")


