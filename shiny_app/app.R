##############################################################################################################
library(shiny)
library(openxlsx)
library(emo)
library(shinyjs)
library(GenomicRanges)
library(VariantAnnotation)
library(DT)
library(Rsamtools)
library(tidyr)
library(dplyr)
library(stringr)
library(SummarizedExperiment)
library(reticulate)
library(future.apply)


#######################################>>>>>>> path to python ###################################################

#use_python("/project/bilyeu_soybean_genomic_merge/anserm/tools/envs/sge/bin/python", required = TRUE)

##################################### Define the UI ###################################################

ui <- fluidPage(
  useShinyjs(), 
  tags$head(
    tags$style(HTML("
      body {
        font-family: Arial, sans-serif;
        background-color: #fff;
      }
      .center-title {
        text-align: center;
        margin-bottom: 30px;
        background-color: #01796F;
        color: white;
        padding: 20px;
        border-radius: 10px;
      }
      .sidebar {
        background-color: #fff;
        padding: 15px;
        border-radius: 10px;
        box-shadow: 0 0 10px rgba(0, 0, 0, 0.1);
      }
      .main-panel {
        background-color: #fff;
      }
      .shiny-input-container {
        margin-bottom: 20px;
      }
      .btn {
        background-color: #909090;
        color: white;
        border: none;
        border-radius: 5px;
        padding: 10px 20px;
        text-align: center;
        text-decoration: none;
        display: inline-block;
        font-size: 14px;
        transition-duration: 0.4s;
        cursor: pointer;
      }
      .btn:hover {
        background-color: white;
        color: black;
        border: 2px solid #909090;
      }
      #loading-message {
        display: none;
        background-color: #f9f9f9;
        padding: 10px;
        border-radius: 5px;
        box-shadow: 0 0 5px rgba(0, 0, 0, 0.2);
        margin-bottom: 20px;
      }
    "))
  ),
  div(class = "center-title",
      titlePanel("Soybean Genome Explorer")),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      selectInput("chromosome", "Select Chromosome:",
                  choices = paste0("Chr", sprintf("%02d", 1:20))),
      
      selectizeInput(
        inputId = "genotype",
        label = "Select genotypes (*required):",
        choices = NULL,  
        multiple = TRUE,
        options = list(placeholder = "Select or search genotypes...", maxOptions = 20, create = FALSE),
      ),
      
      downloadButton("meta_data", "Download Metadata"),
      hr(),
      
      radioButtons("effect", "Select Data:",
                   choices = c("Promoter + Genic (Polymorphic)" = "low",
                               "High Effect Genic Mutations (Polymorphic)" = "high",
                               "High Effect Genic Mutations (All)" = "med")),
      
      
      numericInput("pos_start", "Start Position:", value = 1, min = 1),
      numericInput("pos_end", "End Position:", value = 1000, min = 1000),
      
      
      actionButton("display", HTML(paste0("Display<br>", emo::ji("eyes")))),
      
      downloadButton("downloadData", HTML("Download<br>data")),
      
      textOutput("error_message"),
      
      div(id = "loading-message", "Working on it, please wait..."),
      
      hr(),
      
      div(class = "footer-text",
          HTML("*Please use a position range of < 1 million bp<br>")
      )
      
      
      
    ),
    
    mainPanel(
      class = "main-panel",
      tabsetPanel(
        tabPanel("Data table", DTOutput("table")),
        tabPanel("Summary", DTOutput("summary_table"))
      )
    )
  )
)

############################################# Define the server ##############################################

server <- function(input, output, session) {
  
  
  #############################>>>>>>> paths to genotype and meta data files ###################
  
  genotype_data_path <- "../info_files/genotypes.csv"
  soy_metadata_path <- "../info_files/Soy2939_metadata_dr.txt"
  
  ################################ read in genotype names ###############################
  genotype_file_data <- reactive({
    req(file.exists(genotype_data_path))  # Ensure the file exists
    
    # Read the file into a data frame
    genotype_data <- read.csv(genotype_data_path, header = FALSE, stringsAsFactors = FALSE)
    unique_genotypes <- unique(genotype_data$V1)
    return(unique_genotypes)
  })
  
  observe({
    genotype_data <- genotype_file_data()
    updateSelectizeInput(session, "genotype", 
                         choices = genotype_data,  # Use genotypes as options
                         selected = NULL,
                         server= TRUE)  # No pre-selection
  })
  
  #################################### meta data file #################################
  
  output$meta_data <- downloadHandler(
    filename = function() {
      paste("Soy2939_Metadata", Sys.Date(), ".csv", sep = "")
    },
    content = function(file) {
      req(file.exists(soy_metadata_path))  # Ensure the file exists before proceeding
      soy_metadata <- read.csv(soy_metadata_path, header = FALSE, stringsAsFactors = FALSE)
      write.csv(soy_metadata, file, row.names = FALSE)
    }
  )
  
  
  ############################# Colors for specific values #########################
  color_map <- c(
    'REF' = '#faf3dd',
    'ALT' = '#8fc0a9',
    'HET' = '#c8d5b9',
    'conservative' = '#FF7F50',
    'miss' = '#7FC8F5',
    'splice' = '#9EE85C',
    'fs' = '#F26A55',
    'exon_loss' = '#F26A55',
    'lost' = '#F26A55',
    'gain' = '#F26A55',
    'disruptive' = '#F26A55'
  )
  
  ####################### Function to get the cell color based on its content ######################
  get_cell_color <- function(text) {
    for (key in names(color_map)) {
      if (grepl(key, text, ignore.case = TRUE)) {
        return(color_map[key])
      }
    }
    return('white')  # Default color if no match
  }
  
  
  ################### Reactive expression to load data based on chromosome and effect ################
  
  chromosomeData <- eventReactive(input$display,{
    
    
    #######################################>>>>>>> path to python ###################################################
    
    #use_python("/project/bilyeu_soybean_genomic_merge/anserm/tools/envs/my_env/bin/python", required = TRUE)
    
    req(input$chromosome)
    req(input$genotype)
    
    ############################>>>>>>>>>>>>>>>> read files ###############################
    
    
    imp_tabix <- paste0("../output_final/snpeff/", "Soy2939_", input$chromosome, "_GeneIDs_Subset_Imp_Eff.vcf.gz")
    unimp_tabix <- paste0("../output_final/subset/", "Soy2939_", input$chromosome, "_GeneIDs_Subset.vcf.gz")
    key_file <- paste0("../output_final/key/", "Soy2939_", input$chromosome, "_Key.csv")
    ann_path <- "../info_files/soybase_genome_annotation_v2.0_12-14-2022.txt"
    
    
    
    #################################### save user inputs ##############################
    
    chr_name <- input$chromosome
    start_position <- input$pos_start
    end_position <- input$pos_end
    samples_to_include <- input$genotype
    
    ################################## create and modify df ###########################
    
    # Create a GRanges object for the specified range
    snp_granges <- GRanges(
      seqnames = chr_name,
      ranges = IRanges(start = start_position, end = end_position)
    )
    
    # Define the ScanVcfParam object with range and samples
    vcf_param <- ScanVcfParam(
      which = snp_granges,     # Subset by range
      samples = samples_to_include  # Subset by samples
    )
    
    # Function to read and subset VCF files
    read_and_subset_vcf <- function(vcf_tabix, vcf_param) {
      return(readVcf(vcf_tabix, genome = "unknown", param = vcf_param))
    }
    
    # Use future.apply to process both VCF files in parallel
    plan(multisession)  # Set up parallel processing
    subset_list <- future_lapply(list(imp_tabix, unimp_tabix), 
                                 function(vcf_tabix) read_and_subset_vcf(vcf_tabix, vcf_param))
    
    # The result will be a list with two subsets of VCF data
    vcf_imp <- subset_list[[1]]
    vcf_subset <- subset_list[[2]]
    
    ############################## subset file for getting missing positions #######################
    ###################### create a compatible df to imp ############################################
    
    create_compatible_df <- function(vcf_subset) {
      df <- data.frame(
        Chromosome = seqnames(rowRanges(vcf_subset)),
        Position = start(rowRanges(vcf_subset)),
        Alt = vcf_subset@fixed,
        Info = vcf_subset@info,
        stringsAsFactors = FALSE
      )
      
      genotypes_df <- as.data.frame(geno(vcf_subset)$GT)
      genotype_columns <- colnames(genotypes_df)
      colnames(genotypes_df) <- colnames(geno(vcf_subset)$GT)
      
      df <- cbind(df, genotypes_df) %>%
        mutate(Ref= NA, Alt = NA) %>% # Add empty columns
        select(Chromosome, Position, Ref, Alt, Info.AC, Info.GENE, Info.STRAND, colnames(genotypes_df))%>%
        `row.names<-`(NULL)
      
      
      df <- df %>%
        rename(Alt_Count = Info.AC, Gene = Info.GENE, Strand = Info.STRAND)
      
      
      genotype_columns <- colnames(df)[8:length(colnames(df))]
      
      df <- df %>%
        mutate(across(all_of(genotype_columns), ~ str_replace_all(., "/", "|")))
      
      # Replace / with |
      #  filter(rowSums(.[genotype_columns] == "0|0" | .[genotype_columns] == ".|.") != length(genotype_columns))
      
      return(df)
    }
    
    sub_df <- create_compatible_df(vcf_subset)
    
    
    sub_df_py <- r_to_py(sub_df)
    
    
    ############################## imputed snpeff file #################################
    
    
    ###################### create a df from subset results #########################
    
    create_df <- function(vcf_imp) {
      df <- data.frame(
        Chromosome = seqnames(rowRanges(vcf_imp)),
        Position = start(rowRanges(vcf_imp)),
        Ref = rowRanges(vcf_imp)$REF,
        stringsAsFactors = FALSE
      )
      
      genotypes_df <- as.data.frame(geno(vcf_imp)$GT)
      genotype_columns <- colnames(genotypes_df)
      colnames(genotypes_df) <- colnames(geno(vcf_imp)$GT)
      
      df <- cbind(df, genotypes_df) %>%
        mutate(Alt = NA, Alt_Count=NA, Gene= NA, Strand =NA) %>%
        select(Chromosome, Position, Ref, Alt, Alt_Count, Gene, Strand, colnames(genotypes_df))
      
      return(df)
    }
    
    df <- create_df(vcf_imp)
    
    key <- read.csv(key_file, sep = "\t")
    
    df <- merge(df, key, by = c("Chromosome", "Position", "Ref"))
    df <- df[order(df$Chromosome, df$Position), ]
    
    
    ################################### replace genotype in sample columns with Alt ##########################
    
    py_run_string("
import pandas as pd
import numpy as np
def replace_genotypes(df, samples_to_include):
    
    alt_columns = [col for col in df.columns if col.startswith('ALT')]
    
    if isinstance(samples_to_include, str):
        samples_to_include = [samples_to_include]

    columns_from_filter = samples_to_include

    for acol in alt_columns:
        for col in columns_from_filter:
            df[col] = np.where(df[col] == f'{int(acol[3:]):d}|{int(acol[3:]):d}', df[acol] + '|ALT', df[col])

    for col in columns_from_filter:
        df[col] = np.where(df[col] == '0|0', df['Ref'] + '|REF', df[col])

    for col in columns_from_filter:
        df[col] = np.where(df[col].apply(lambda x: '|' in x and len(x) == 3 and x.split('|')[0] != x.split('|')[1]), 'HET', df[col])

    for col in columns_from_filter:
        df[col] = df[col].apply(lambda x: x.replace('|ALT', '') if x.count('|') > 2 else x)
    
    alt_columns = sorted([col for col in df.columns if col.startswith('ALT')], key=lambda x: int(x[3:]))
    
    df['Alt'] = df[alt_columns].apply(lambda row: row.dropna().tolist(), axis=1)
    
    df['Alt'] = df['Alt'].apply(lambda x: ', '.join(map(str, x)))
    
    df['Alt'] = df['Alt'].apply(lambda x: ', '.join([val.split('|')[0] for val in x.split(', ')]).strip(', '))
    
    df = df.drop(columns=alt_columns)
    
    return df
")
    
    replace_genotypes <- py$replace_genotypes
    
    df_py <- r_to_py(df)
    
    # Apply the Python function
    df_py <- replace_genotypes(df_py, samples_to_include)
    
    
    
    
    ######################################### add missing marks ###################################################
    
    
    py_run_string("
import pandas as pd
def add_imp_markers(df_py, sub_df_py):
    
    def find_missing_coordinates(df):
        missing_coordinates = []
        for row_idx, row in df.iterrows():
            for col_idx, value in row.items():
                if value == '.|.':
                    missing_coordinates.append((row_idx, col_idx))
        return missing_coordinates
    
    
    
    # Find missing coordinates in df1
    missing_coords = find_missing_coordinates(sub_df_py)
    
    for row_idx, col_idx in missing_coords:
        df_py.loc[row_idx, col_idx] += '+'
        
    df_py = pd.merge(df_py, sub_df_py[['Chromosome', 'Position', 'Gene', 'Strand', 'Alt_Count']], on=['Chromosome', 'Position'], suffixes=('_df1', '_df2'))

    df_py['Gene'] = df_py['Gene_df2']
    df_py['Strand'] = df_py['Strand_df2']
    df_py['Alt_Count'] = df_py['Alt_Count_df2']

    # Drop redundant columns
    df_py = df_py.drop(columns=['Gene_df1', 'Strand_df1', 'Alt_Count_df1', 'Gene_df2', 'Strand_df2', 'Alt_Count_df2'])
    
    columns = list(df_py.columns)
    columns.remove('Gene')
    columns.remove('Strand')
    columns.remove('Alt')
    columns.remove('Alt_Count')
    columns.insert(3, 'Gene')   # Insert Gene as 4th column
    columns.insert(4, 'Strand')  # Insert Strand as 5th column
    columns.insert(5, 'Alt')
    columns.insert(6, 'Alt_Count')
    df_py = df_py[columns]

    
    return df_py
")
    
    add_imp_markers <- py$add_imp_markers
    
    
    
    # Apply the Python function
    df_final <- add_imp_markers(df_py, sub_df_py)
    
    #if (length(samples_to_include) > 1) {
    #df_final <- df_final[apply(df_final[, 8:ncol(df_final)], 1, function(row) length(unique(row)) > 1), ]
    #}
    
    filter_variants <- function(df, effect, samples_to_include) {
      # Define the regex pattern for variant effects (used for "med" and "high")
      effect_terms <- c('miss', 'fs', 'exon_loss', 'lost', 'gain', 
                        'disruptive', 'conservative', 'splice')
      pattern <- paste(effect_terms, collapse = "|")
      
      # Apply filters based on the specified effect level
      if (effect == "low") {
        # For "low": Filter rows where columns 8+ have >1 unique value
        if (length(samples_to_include) > 1) {
          df <- df[apply(df[, 8:ncol(df), drop = FALSE], 1, 
                         function(row) length(unique(row)) > 1), ]
        }
        
      } else if (effect == "med") {
        # For "med": Filter rows containing any of the effect terms (case-insensitive)
        if (length(samples_to_include) > 1) {
          df <- df[apply(df, 1, function(row) {
            any(grepl(pattern, row, ignore.case = TRUE))
          }), ]
        }
        
      } else if (effect == "high") {
        # For "high": Combine both filters
        if (length(samples_to_include) > 1) {
          # 1. First apply the "low"-style filter (columns 9+)
          df <- df[apply(df[, 8:ncol(df), drop = FALSE], 1, 
                         function(row) length(unique(row)) > 1), ]
          # 2. Then apply the "med"-style filter (effect terms)
          df <- df[apply(df, 1, function(row) {
            any(grepl(pattern, row, ignore.case = TRUE))
          }), ]
        }
      }
      
      return(df)
    }
    
    
    df_final <- filter_variants(df_final, effect = input$effect, samples_to_include)
    
    ############################################## add annotations #####################################
    
    py_run_string("
import pandas as pd
def add_ontologies(df_final, ann_path):
    
    ######## filter and subset annotations
    df_ann = pd.read_csv(ann_path, delimiter = '\t')
    df_ann = df_ann[['Gene_ID', 'Gene Ontology Molecular Function Descriptions']]
    df_ann.rename(columns={'Gene_ID': 'Gene', 'Gene Ontology Molecular Function Descriptions': 'Gene_Ontology'}, inplace=True)
    
    df_ann = df_ann.drop_duplicates()
    
    ###### merge
    df_final = pd.merge(df_final, df_ann, on='Gene', how='left')
    
    desired_order = ['Chromosome', 'Position', 'Ref', 'Alt', 'Alt_Count','Gene','Strand', 'Gene_Ontology']
    
    df_final = df_final[desired_order + [col for col in df_final.columns if col not in desired_order]]


    return df_final
")
    
    
    
    add_ontologies <- py$add_ontologies
    
    #ann_path <- "/project/bilyeu_soybean_genomic_merge/anserm/projects/SGE/info_files/soybase_genome_annotation_v2.0_12-14-2022.txt"
    
    df_final <- add_ontologies(df_final, ann_path)
    
    df_final$Gene <- sapply(df_final$Gene, function(id) {
      if (!is.na(id)) {
        base_url <- "https://legacy.soybase.org/sbt/search/search_results.php?category=FeatureName&version=Glyma2.0&search_term="
        url <- gsub('.*?\\("([^"]+)",.*', '\\1', id)
        sprintf('<a href="%s%s" target="_blank">%s</a>', base_url, id, id)
      } else {
        NA
      }
    })
    
    return(df_final)
  })
  
  ##################### Reactive expression for filtered data based on user selections #####################
  filtered_data <- eventReactive(input$display,{
    df <- chromosomeData()
    
    if (!is.null(input$columns) && length(input$columns) > 0) {
      df <- df[, c("Chromosome", "Position", "Gene", "Strand", "Gene_Ontology", input$columns), drop = FALSE]
    }
    
    
    return(df)
  })
  
  # Reactive expression to generate the summary table
  summary_data <- eventReactive(input$display,{
    df <- filtered_data()
    
    if (input$effect == "high" && nrow(df) > 0) {
      summary_df <- aggregate(Gene_Ontology ~ Gene, data = df, function(x) paste(unique(x), collapse = "; "))
      return(summary_df)
    } else {
      return(data.frame(Status = "Not Available"))
    }
  })
  
  # Update column selection input based on the data
  observeEvent(input$display, {

    # Validate input before running
    error_msg <- NULL
    # Check if positions are numeric
    if (!is.numeric(input$pos_start) || !is.numeric(input$pos_end)) {
      error_msg <- "Error: Start and End Position must be numeric."
    } 
    # Check if positions are greater than 0
    else if (input$pos_start <= 0 || input$pos_end <= 0) {
      error_msg <- "Error: Start and End Position must be greater than 0."
    } 
    # Check if End Position is greater than Start Position
    else if (input$pos_end < input$pos_start) {
      error_msg <- "Error: End Position must be greater than Start Position."
    } 
    # Check if the range is no more than 1,000,000
    else if ((input$pos_end - input$pos_start) > 1000000) {
      error_msg <- "Error: The range between Start and End Position should be no more than 1,000,000."
    } 
    # Check if the range is greater than 1
    else if ((input$pos_end - input$pos_start) <= 1) {
      error_msg <- "Error: The range between Start and End Position must be greater than 1."
    }
    # Check if a genotype is selected
    else if (is.null(input$genotype) || length(input$genotype) < 2) {
      error_msg <- "Error: Please select at least two genotypes before proceeding."
    }
    
    # If there is an error, display it and stop execution
    if (!is.null(error_msg)) {
      output$error_message <- renderText(error_msg)
      output$table <- renderDT({ NULL })
      output$summary_table <- renderDT({ NULL })
      return()
    }
    
    # Clear previous error message if validation passes
    output$error_message <- renderText("")
    
    shinyjs::show("loading-message")
    on.exit(shinyjs::hide("loading-message"))
    
    
    df <- chromosomeData()
    
    if (nrow(df) == 0 || is.null(df)) {
      showNotification("No data available in the dataset.", type = "warning", duration = NULL)
      output$table <- renderDT({ NULL })
      output$summary_table <- renderDT({ NULL })
      return()
    }
    
    output$table <- renderDT({
      dat <- filtered_data()
      datatable(dat, escape = FALSE, options = list(
        pageLength = 10,
        scrollX = TRUE,
        autoWidth = TRUE,
        #columnDefs = list(list(width = '100px', targets = "_all")),
        columnDefs = list(
          list(list(width = '100px', targets = "_all"))
        )
        
      )) %>%
        formatStyle(
          columns = names(dat)[9:ncol(dat)],
          backgroundColor = styleEqual(
            unique(unlist(dat)),
            sapply(unique(unlist(dat)), get_cell_color)
          )
        ) %>%
        formatStyle(
          columns = 8:ncol(dat),
          width = '150px',
          whiteSpace = 'normal',
          overflow = 'visible',
          wordBreak = 'break-word'
        )
    })
    
    
    output$summary_table <- renderDT({
      dat <- summary_data()
      if (nrow(dat) > 0) {
        datatable(dat, escape = FALSE, options = list(
          pageLength = 10,
          scrollX = TRUE
        ))
      } else {
        datatable(dat, escape = FALSE, options = list(
          dom = 't'
        ))
      }
    })
  })
  
  # Download handler for the data
  
  output$downloadData <- downloadHandler(
    filename = function() {
      req(input$chromosome)  # Ensure a chromosome is selected
      paste("soybean_data_", input$chromosome, ".xlsx", sep = "")
    },
    content = function(file) {
      wb <- createWorkbook()
      
      dat <- filtered_data()
      
      dat$Gene <- sapply(dat$Gene, function(x) {
        if (grepl('<a href=', x)) {
          url <- sub('.*<a href="([^"]+)".*', '\\1', x)
          display_text <- sub('.*">([^<]+)</a>.*', '\\1', x)
          return(paste0('=HYPERLINK("', url, '", "', display_text, '")'))
        } else {
          return(x)
        }
      })
      
      class(dat$Gene)<-"formula"
      
      
      # Add the main data worksheet
      addWorksheet(wb, "Data")
      writeData(wb, "Data", dat)
      
      # Define styles based on color_map
      styles <- lapply(names(color_map), function(key) {
        createStyle(fgFill = color_map[[key]], border = "TopBottomLeftRight")
      })
      names(styles) <- names(color_map)
      
      # Apply styles based on cell values
      for (col in 1:ncol(dat)) {
        for (style_name in names(styles)) {
          cell_indices <- which(grepl(style_name, dat[[col]]))
          if (length(cell_indices) > 0) {
            addStyle(wb, sheet = "Data", style = styles[[style_name]], rows = cell_indices + 1, cols = col, gridExpand = TRUE)
          }
        }
      }
      
      # Apply styles and borders to the summary data if the effect is "high"
      if (input$effect == "high") {
        summary_dat <- summary_data()
        
        summary_dat$Gene <- sapply(summary_dat$Gene, function(x) {
          if (grepl('<a href=', x)) {
            url <- sub('.*<a href="([^"]+)".*', '\\1', x)
            display_text <- sub('.*">([^<]+)</a>.*', '\\1', x)
            return(paste0('=HYPERLINK("', url, '", "', display_text, '")'))
          } else {
            return(x)
          }
        })
        
        class(summary_dat$Gene)<-"formula"
        addWorksheet(wb, "Summary")
        writeData(wb, "Summary", summary_dat)
        
        for (col in 1:ncol(summary_dat)) {
          for (style_name in names(styles)) {
            cell_indices <- which(grepl(style_name, summary_dat[[col]]))
            if (length(cell_indices) > 0) {
              addStyle(wb, sheet = "Summary", style = styles[[style_name]], rows = cell_indices + 1, cols = col, gridExpand = TRUE)
            }
          }
        }
      }
      
      
      # Save the workbook
      saveWorkbook(wb, file, overwrite = TRUE)
    }
  )
}

shinyApp(ui = ui, server = server)
