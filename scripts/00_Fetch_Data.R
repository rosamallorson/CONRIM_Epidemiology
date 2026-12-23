#******************************* Utils ************************************#

# Rename columns based on c(new_name = existing_name) mapping
# and retain only the specified columns.

select_rename_columns <- function(data, mapping) {
  
  return(
    data %>%
      dplyr::rename(any_of(mapping)) %>%
      dplyr::select(any_of(names(mapping)))
  )
  
}


#******************************* Fetch Live ODK Data ************************#

fetch_live_data <- function(cred_file = "ODK_cred.R") {
  
  # Load required packages
  library(httr)
  library(jsonlite)
  library(readr)
  library(dplyr)
  
  # Load ODK credentials and configuration
  if (!file.exists(cred_file)) {
    stop("ODK credentials file not found: ", cred_file)
  }
  
  sys.source(cred_file, envir = environment())
  
  # Validate credentials
  if (is.null(ODK_URL) || is.null(ODK_EMAIL) ||
      is.null(ODK_PASSWORD)) {
    stop("Missing ODK credentials in ODK_cred.R")
  }
  
  if (any(!nzchar(c(ODK_URL, ODK_EMAIL, ODK_PASSWORD)))) {
    stop("One or more ODK credentials are empty.")
  }
  
  # ODK configuration
  project_id <- ODK_PROJECT_ID
  form_id    <- ODK_FORM_ID
  
  # === 1) Authenticate and obtain session token ===
  
  auth_resp <- httr::POST(
    url = paste0(ODK_URL, "/v1/sessions"),
    body = list(
      email = ODK_EMAIL,
      password = ODK_PASSWORD
    ),
    encode = "json",
    httr::user_agent("R-ODK-fetch/1.0")
  )
  
  if (httr::http_error(auth_resp)) {
    stop(
      sprintf(
        "Authentication failed [%s]: %s",
        httr::status_code(auth_resp),
        httr::content(auth_resp, as = "text", encoding = "UTF-8")
      )
    )
  }
  
  auth_content <- httr::content(
    auth_resp,
    as = "parsed",
    type = "application/json"
  )
  
  token <- auth_content$token
  
  if (is.null(token) || !nzchar(token)) {
    stop("Received empty token from ODK.")
  }
  
  # === 2) Fetch submissions as CSV ===
  
  subs_url <- paste0(
    ODK_URL,
    "/v1/projects/", project_id,
    "/forms/", form_id,
    "/submissions.csv"
  )
  
  subs_resp <- httr::GET(
    url = subs_url,
    httr::add_headers(
      Authorization = paste("Bearer", token)
    ),
    httr::user_agent("R-ODK-fetch/1.0")
  )
  
  if (httr::http_error(subs_resp)) {
    stop(
      sprintf(
        "Download failed [%s]: %s",
        httr::status_code(subs_resp),
        httr::content(subs_resp, as = "text", encoding = "UTF-8")
      )
    )
  }
  
  # === 3) Read CSV directly into R ===
  
  submissions <- readr::read_csv(
    httr::content(subs_resp, as = "raw"),
    show_col_types = FALSE,
    guess_max = 10000
  ) %>%
    dplyr::rename_with(
      ~ gsub("-", ".", .x, fixed = TRUE)
    )
  
  return(submissions)
  
}

follow_data <- fetch_live_data()