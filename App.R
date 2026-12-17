#TODO
#Error messages
#Change app name

#TODO Done --> pending review:
#Fix H1N1 epitope classification

#VIC = Influenza B Victoria Lineage
#VIC antigenicity equation derivation paper: 10.1038/s41598-020-80895-w
#H3N2 and H1N1 antigenicity equation derivation paper: 10.1371/journal.pone.0139958

packages <- c("ggplot2","data.table","shiny","plotly","cli","shinycssloaders","DT","r3dmol","bio3d","Biostrings","pwalign","bslib","msaR","tidyverse","ggpubr","gridExtra","htmlwidgets","webshot2","magick")
invisible(lapply(packages, library, character.only = TRUE))
data(BLOSUM100)
source("R/config.R")
source("R/utils.R")
options(shiny.maxRequestSize = 1024 * 1024 * 2048) # 2 GB
#unlink("result", recursive = TRUE)

brrep <- function(pixels = 20) {
  div(style = sprintf("height: %dpx;", pixels))
}

# Define UI ----
ui <- fluidPage(
  tags$head(
    tags$style(HTML("
    .accordion-body .shiny-options-group label { display: flex; align-items: flex-start; gap: 0.5rem; }
    .accordion-body .shiny-options-group input[type=checkbox] { position: static; margin: 0.3em 0 0 0; flex-shrink: 0; }
                    ")),
    tags$script(HTML("
    (function() {
      var savedY = null, timer = null;

      function restore() {
        if (savedY !== null) window.scrollTo(0, savedY);
      }

      $(document).on('click', 'input[type=file]', function() {
        savedY = window.scrollY;
        clearTimeout(timer);
        timer = setTimeout(function() { savedY = null; }, 3000);
      });
      
      $(document).on('mousedown', 'input[type=file], .btn-file', function() {
      savedY = window.scrollY;
      clearTimeout(timer);
      timer = setTimeout(function() { savedY = null; }, 3000);
      });

      $(document).on('shiny:value shiny:idle', function() {
        if (savedY !== null) requestAnimationFrame(restore);
      });
      
      $(document).on('focusin', 'input[type=file]', function() {
      if (savedY !== null) requestAnimationFrame(restore);
      });
      
    })();
  "))),
  theme = bs_theme(version = 5, bootswatch = "brite") |>
    bs_add_rules(".nav-pills {gap:.5rem}.nav-pills > li {flex:1}.nav-pills .nav-link {text-align: center; font-size: clamp(1rem, 1.4vw, 1.4rem); border: 2px solid var(--bs-border-color); box-shadow: 3px 3px 0 var(--bs-border-color)}.nav-pills .nav-link.active {background-color: var(--bs-primary);color: var(--bs-dark)}"),
  
  titlePanel(
    div(p("<name_pending> \n", tags$em('@TropMed')),
        tags$style(HTML("body{margin-top: 50px;}")),
        style = "min-height: 120px; display: flex; justify-content: center;
      align-items: center; width: 100%; font-family: 'Times New Roman'; font-size: 3.5vw")),
  
  # Main panel content first
  tabsetPanel(type = "pills",
              tabPanel("Demo",
                       tags$style(HTML("body {margin-right: 150px;margin-left: 150px;margin-bottom: 150px;}")),
                       fluidRow(tags$p("Welcome to <name_pending>! A tool for testing if your influenza virus strain works with current vaccine strains in circulation!")),
                       fluidRow(
                         column(
                           width = 12,
                           br(),
                           div(id = "demo_report_section",
                               div(class = "card bg-primary mb-3",style = "font-size:17px; text-align:center; border:2px solid; padding:15px; border-radius:10px; width:100%; margin:0 auto; box-shadow: 4px 4px 0 #000;",textOutput("demo_report"))
                           )
                         )
                       ),
                       br(),
                       fluidRow(
                         column(
                           width = 12,
                           div(id="antigenicity_demo_section",
                               div(style = "width: 100%; margin: 0 auto;",plotlyOutput("plot_antigencity", height = "500px"))))),
                       hr(),
                       fluidRow(
                         column(width = 10,offset=1,
                                div(id="demo_protein_model_section",
                                    #div(style = "font-size: 17px;",style = "text-align: center;",textOutput("num_epitope")),
                                    selectInput(inputId = "protein_file",
                                                label = "Choose Protein Model to Visualise Hemagglutinin Mutations On:",
                                                list("H1N1" = "3LZG",
                                                     "H3N2" = "4WE9",
                                                     "Influenza B" = "4FQM"),
                                                width = 999),
                                    r3dmolOutput("mol", height = "500px"),
                                    br(),
                                    plotlyOutput("plot_epitope", height = "300px", width = "100%")
                                )
                         )
                       ),
                       hr(),
                       br(),
                       fluidRow(column(width = 12,dataTableOutput("segment_summary")))),
              tabPanel("User's analysis",
                       tags$style(HTML("body {margin-right: 150px;margin-left: 150px;}.radio label, .radio-inline {white-space: nowrap; font-size: 17px;}.control-label {font-size: 18px; font-weight: 600;}.btn, .btn-file, .form-control, .selectize-input, .selectize-dropdown {font-size: 17px;}")),
                       fluidRow(
                         column(
                           width = 12,
                           div(class="alert alert-dismissible alert-warning", style = "font-size:17px; border:2px solid; padding:15px; border-radius:10px; width:100%; margin:0 auto; box-shadow: 4px 4px 0 #000;",
                               tags$button(type="button", class="btn-close", `data-bs-dismiss`="alert"),
                               tags$h1("TO SET YOUR EXPECTATIONS"),
                               tags$br(),
                               "This app was not designed for absolute values in vaccine efficacy. The linear models powering the app each have the following R",tags$sup("2")," values per subtype:",
                               tags$br(),
                               "- Influenza B: 0.61",
                               tags$br(),
                               "- H1N1: 0.68",
                               tags$br(),
                               "- H3N2: 0.83",
                               brrep(30),
                               "This app was designed to give you quick and intuitively interpretable answers, to compare the relative predicted efficacy of your vaccine against various viruses to your desire",
                               brrep(30),
                               "When the proportion of mutations to conserved sequences at the most divergent epitope drops above 0.442, the predicted vaccine efficacy drops below 0"))),
                       br(),
                       fluidRow(
                         column(
                           width = 12,
                           div(class="card bg-primary mb-3", style = "font-size:17px; border:2px solid; background-color; padding:15px; border-radius:10px; width:100%; margin:0 auto; box-shadow: 4px 4px 0 #000;",
                               tags$h2("Oversimplified Walkthrough:"),
                               tags$br(),
                               "Input:",
                               tags$br(),
                               "- If you're doing assembly and antigenicity: Your virus reads for a single viral gene in 1 fasta file",
                               tags$br(),
                               "- If you're only doing antigenicity: All your virus sequences in 1 fasta file",
                               tags$br(),
                               "- Your single vaccine sequence in 1 fasta file (or you can select one from the database by selecting \"No\" in \"Do you have your own vaccine sequence?\")",
                               tags$br(),
                               "- Your virus sample's subtype: H1N1, H3N2, or Influenza B",
                               tags$br(),
                               "- Optionally: the collection date",
                               brrep(30),
                               "Outputs:",
                               tags$br(),
                               "- Antigenicity Plot of vaccine compared against all viruses in input and random sample of database virus sequences",
                               tags$br(),
                               "- Alignment of user input sequences",
                               tags$br(),
                               "- List of amino acid mismatches, 3D modelling of mismatches, and bar charts showing distribution of mismatches across epitopes",
                               brrep(30),
                               "Interpretation:",
                               tags$br(),
                               "- The vaccine efficacy is the proxy score from calculated antigenicity",
                               tags$br(),
                               "- The fraction of symptomatic cases among the unvaccinated that would be prevented by vaccination"))
                       ),
                       br(),
                       fluidRow(
                         column(
                           width = 12,
                           div(class="card bg-info mb-3", style = "font-size:17px; text-align:center; border:2px solid; background-color; padding:15px; border-radius:10px; width:100%; margin:0 auto; box-shadow: 4px 4px 0 #000;",
                               tags$h2("Simple terms explanation of \"Vaccine Efficacy\""),
                               tags$br(),
                               "It represents the relative reduction in infection rate between two groups",
                               brrep(30),
                               "For Example: Given a population of vaccinated people and a population of unvaccinated people, both of equal sizes, and 100 of the unvaccinated display influenza symptoms but only 60 of the vaccinated display influenza symptoms, therefore there's a difference of 40 in number of sick individuals, the efficacy is 40%"))
                       ),
                       br(),
                       fluidRow(
                         column(
                           width = 6,
                           br(),
                           radioButtons(inputId = "radio", label = "Analysis Type", 
                                         choices = list( "Genome Assembly with Antigenicity Prediction" = 1, "Antigenicity Prediction Only" = 2),
                           )
                         ),
                         column(
                           width = 6,
                           br(),
                           conditionalPanel(
                             condition = "input.radio == 1",
                             fileInput("fastq_files", "Upload Virus FASTQ File", multiple = FALSE,
                                       accept = c(".fastq",".fastq.gz", ".fq",".fq.gz","application/gzip","application/x-gzip"))
                           ),
                           conditionalPanel(
                             condition = "input.radio == 2",
                             fileInput(
                               "fasta_files", 
                               "Upload Virus FASTA File", 
                               multiple = FALSE,
                               accept = c(".fasta",".fasta.gz", ".fa",".fa.gz")
                             )
                           )
                         ),
                         column(
                           width = 6,
                           br(),
                           div(class = "accordion",
                             div(class="accordion-item",
                                 h1(class="accordion-header",
                                    id="headingOne",
                                    tags$button(type="button", class="accordion-button", style = "font-size: 1rem; font-weight: 600;", `data-bs-toggle` = "collapse", `data-bs-target` = "#collapseOne", `aria-expanded`="false", `aria-controls`  = "collapseOne", "WHO reference strains")
                                    ),
                                   div(id="collapseOne", class="accordion-collapse collapse show", `aria-labelledby`="headingOne",
                                       div(class="accordion-body",
                                           uiOutput("ref_vaxstrain_ui")
                                           )
                                       )
                                   )
                                 )
                             ),
                         column(
                           width = 6,
                           br(),
                           radioButtons(inputId = "vaxtype",label = "Do you have your own vaccine sequence?",
                             choices = list("Yes" = 1,"No" = 2)
                           )
                         ),
                         column(
                           width = 6,
                           conditionalPanel(condition = 'input.vaxtype == 2',
                                            radioButtons(
                                              inputId = "subtype_choice",
                                              label = "Vaccine Type",
                                              choices = list(
                                                "H1N1" = "H1N1",
                                                "Influenza B" = "VIC",
                                                "H3N2" = "H3N2",
                                                "WHO H1N1 references" = "H1N1_ref",
                                                "WHO H3N2 references" = "H3N2_ref",
                                                "WHO Influenza B references" = "VIC_ref"
                                                )
                                              )
                                            ),
                           conditionalPanel(condition = "input.vaxtype == 1",
                                            br(),
                                            fileInput("vax_fastafiles", "Upload Vaccine Protein FASTA File", multiple = FALSE,
                                                      accept = c(".fasta",".fasta.gz", ".fa",".fa.gz")),
                                            radioButtons(inputId = "uploaded_subtype", label="What's your sample's subtype?",
                                                         choices = list("H1N1" = "H1N1", "Influenza B"="VIC", "H3N2"="H3N2")))
                         ),
                         column(
                           width = 6,
                           uiOutput("vax_strain_ui")
                         ),
                         column(
                           width = 6,
                           dateInput("date1", "Collected Date:", value = "2020-02-10")
                         ),
                         column(
                           width = 6,
                           br(), # adds spacing before button
                           actionButton("run_pipeline", "Start", class = "btn-primary")
                         )
                       ),
                       br(),
                       br(),
                       fluidRow(
                         column(
                           width = 12,
                           div(class="card bg-primary mb-3", style = "font-size:17px; text-align:center; 
                               padding:15px; border-radius:10px; width:100%; 
                               margin:0 auto; box-shadow: 4px 4px 0 #000;", uiOutput("demo_report_user")),
                           br(),
                           div(
                             style = "width: 100%; margin: 0 auto;",
                             plotlyOutput("plot_antigencity_user", height = "700px")
                           ),
                         )
                       ),
                       brrep(4),
                       fluidRow(
                         column(
                           width=12,
                           msaROutput("alignment", height="500px", width = "100%")
                         )
                       ),
                       br(),
                       fluidRow(
                         column(
                           width=12,
                           uiOutput("vaxvirus_selector_ui")
                         )
                       ),
                       br(),
                       fluidRow(
                         column(
                           width=12,
                           h4("Amino Acid Differences/Mismatches"),
                           tags$div(style="font-size: 17px;white-space: pre-wrap;", textOutput("mismatches")),
                           brrep(40),
                           h4("Sorted:"),
                           tags$div(style="font-size: 17px; white-space: pre-wrap;",textOutput("mismatches_sorted"))
                         )
                       ),
                       br(),
                       fluidRow(
                         column(
                           width = 12,
                           div(class="card bg-primary mb-3", style = "font-size:17px; text-align:center; border:2px solid; background-color; padding:15px; border-radius:10px; width:100%; margin:0 auto; box-shadow: 4px 4px 0 #000;",
                               "Orange = epitope site A | Yellow = epitope site B | Green = epitope site C",
                               tags$br(),
                               "Blue = epitope site D | Purple = epitope site E"))
                       ),
                       br(),
                       fluidRow(
                         column(
                           width=12,
                           radioButtons(inputId = "highlighter",label="3D Model Highlighting Mode", 
                                        choices = c("No epitope highlighting" = "1",
                                                    "All epitopes highlighted" = "2",
                                                    "Selective Highlighting (click on bar chart to choose)" = "3"),
                                        selected = "2",
                                        inline = TRUE)
                         )
                       ),
                       fluidRow(
                         column(
                           width = 10,
                           offset = 1,
                           uiOutput("protein_analysis_user"),
                           r3dmolOutput("mol_user", height = "500px")
                           )
                         ),
                       br(),
                        fluidRow(
                          column(
                            width = 12,
                           plotlyOutput("plot_epitope_ratio_user", height = "500px", width = "100%")
                           )
                          ),
                       br(),
                       fluidRow(
                         column(
                           width = 12,
                           plotlyOutput("plot_epitope_user", height = "500px", width = "100%")
                         )
                       ),
                       br(),
                       fluidRow(
                         column(
                           br(),
                           width = 12,
                           dataTableOutput("segment_summary_usr")
                         )
                       ),
                       br(),
                       fluidRow(
                         column(
                           width = 6,
                           br(),
                           downloadButton("export", "Export your report as PDF", class = NULL)
                         )
                       )
              ),
              tabPanel("Help (Eng)",
                       tags$style(HTML(
                         ".tab-content {font-size:17px !important;} body {margin-right: 150px;margin-left: 150px;}.radio label {white-space: nowrap;}.fon")),
                       br(),
                       fluidRow(
                         tags$h1("Welcome to FluWatch, the influenza vaccine antigenicity detector!"),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         tags$h2("User-input data guide"),
                         brrep(4),
                         tags$p("Start off by selecting if you wanna do both genome assembly and antigenicity prediction, or just antigenicity prediction."),
                         tags$p("If you're doing genome assembly and antigenicity prediction, you need to provide a FastQ file of your desired influenza strain's haemagglutinin protein DNA sequencing data."),
                         brrep(1),
                         tags$img(src = "app_images/genomeassem+antigen.png", style = "width: 65%; height: 65%"), 
                         brrep(10),
                         tags$p("If you're only doing antigenicity prediction, you need to provide a Fasta file of your desired influenza strain's haemagglutinin protein's DNA sequence"),
                         brrep(1),
                         tags$img(src = "app_images/antigenonly.png", style = "width: 65%; height: 65%"),
                         brrep(2),
                         tags$p("Either way, the upload should only take a few seconds"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$p("Once the upload is complete, you need to select a vaccine strain to compare against"),
                         brrep(2),
                         tags$img(src="app_images/analysisinput.png", width="100%", height="100%"),
                         brrep(2),
                         tags$p("The selection starts with whether the inactivated vaccine targets H1N1, VIC, or H3N2, select as appropriate"),
                         tags$p("Then, the dropdown menu will show you the vaccine strains in the given target you selected available for comparing against"),
                         tags$p("The number of options per vaccine target will be updated over time as more data gets added to the database"),
                         tags$p("The default selection is H1N1 strain A/California/7/2009"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$p("If you want, there is an option to change the collection date of your data"),
                         tags$img(src="app_images/dateselection.png", width="100%", height="100%"),
                         tags$p("It simply eases the comparison of the antigenicity against different vaccine strains, but it has little effect on the final result"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h2("Results interface guide"),
                         brrep(4),
                         tags$p("The results page is divided into 4 sections:"),
                         tags$p("1.  Antigenicity Plot"),
                         tags$p("2.  Amino Acid Difference/Mismatch List"),
                         tags$p("3.  Sequence Alignment Viewer"),
                         tags$p("4.  Mutant Epitope Molecular Visualisation Panel"),
                         tags$p("5.  Mutant Epitope Plot"),
                         tags$p("6.  User Input Statistic Summary"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h4("Antigenicity Plot"),
                         tags$p("This plot shows the predicted efficacy of your selected vaccine against your selected virus strain given by the HA gene sequence."),
                         tags$img(src="app_images/antigenicityplotuser1.png", width="100%", height="100%"),
                         tags$p("Above the plot, the summary of how well your selected vaccine strain performs against your selected virus strain is indicated in percentage change."),
                         tags$p("In the plot, the red dotted line indicates the theoretically ideal level of performance your vaccine should perform at while each virus strain stored in the database is distributed across the X-axis by the collection date and season, and each virus' performance is indicated by the Y-axis."),
                         tags$p("The level of your red triangle indicates how well your selected vaccine was predicted to perform it against other viral strains across the years, so don't feel too disappointed if it's underperforming a bit in the model, most vaccines do anyway."),
                         tags$p("Hover over any of the points to see which specific influenza strain is being represented, as well as its collection date and the vaccine's predicted efficacy against said strain."),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h4("Amino Acid Differences/Mismatches"),
                         tags$img(src="app_images/aminoacidmismatch.png", width="100%", height="100%"),
                         tags$p("This block first shows the full list of all sequential differences and mismatches (gaps included) between the protein sequences of the vaccine and the influenza strain's hemagglutinin. Immediately below is a list showing all the known mutations, except gaps, sorted into the five canonical epitopes, or none at all if their locations do not match any epitope's locations"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h4("Sequence Alignment Viewer"),
                         tags$img(src="app_images/alignment.png", width="100%", height="100%"),
                         tags$p("Here, the entire protein sequence alignment between the user-inputted influenza and vaccine strains are displayed, with the user-input influenza strain being the upper sequence, while the vaccine strain is the lower one. The msaR package used allows for many visual customisations, XXX"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h4("Mutant Epitope Molecular Visualisation Panel"),
                         tags$img(src="app_images/usermoleculemodel.png", width="100%", height="100%"),
                         tags$p("This panel generates an interactive 3D model of existing hemagglutinin structures, where the locations of all mutations on your given virus strain (relative to the consensus sequence in the app's database) will also be mapped out. Only the mutations on any of the 5 canonical epitopes are displayed."),
                         tags$p("There are currently 10 models to select from, which you can select from the dropdown menu above the panel. Each option is indicated by the specific influenza strain followed by its official name."),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h4("Mutant Epitope Plot"),
                         tags$img(src="app_images/userepitopeplot.png", width="100%", height="100%"),
                         tags$p("This panel shows the distribution of the total mutations found in your virus strain across the 5 canonical epitopes A through E. It's just a basic bar chart showing how many mutations are at each epitope. The more mutations you have, the greater the reduction in vaccine efficacy due to divergence from conditions supporting antigenicity")
                       )
              ),
              tabPanel("Help (Thai)",
                       tags$style(HTML(
                         "body {
                           margin-right: 150px;
                           margin-left: 150px;
                         }
                         .radio label {
                         white-space: nowrap;
                         }"
                       )),
                       br(),
                       fluidRow(
                         tags$h1("ยินดีต้อนรับสู่ FluWatch เครื่องมือตรวจสอบคุณสมบัติทางแอนติเจนของวัคซีนไข้หวัดใหญ่!"),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         tags$h2("คู่มือสำหรับข้อมูลที่ผู้ใช้ป้อนเข้า"),
                         brrep(4),
                         tags$p("เริ่มต้นด้วยการเลือกก่อนว่าคุณต้องการทำการประกอบจีโนมและการทำนายแอนติเจนิกส์พร้อมกัน หรือต้องการทำนายแอนติเจนิกส์เพียงอย่างเดียว"),
                         tags$p("หากคุณกำลังดำเนินการประกอบจีโนมและการทำนายแอนติเจน คุณต้องจัดเตรียมไฟล์ FastQ ที่มีข้อมูลลำดับดีเอ็นเอของโปรตีนฮีแมกกลูตินินของสายพันธุ์ไวรัสไข้หวัดใหญ่ที่คุณต้องการ"),
                         brrep(1),
                         tags$img(src = "app_images/genomeassem+antigen.png", style = "width: 65%; height: 65%"), 
                         brrep(10),
                         tags$p("หากคุณต้องการทำนายแอนติเจนิกส์เพียงอย่างเดียว คุณต้องจัดเตรียมไฟล์ Fasta ที่มีลำดับดีเอ็นเอของโปรตีนฮีแมกกลูตินินของสายพันธุ์ไวรัสไข้หวัดใหญ่ที่คุณต้องการ"),
                         brrep(1),
                         tags$img(src = "app_images/antigenonly.png", style = "width: 65%; height: 65%"),
                         brrep(2),
                         tags$p("ไม่ว่าจะด้วยวิธีใด การอัปโหลดก็น่าจะใช้เวลาเพียงไม่กี่วินาทีเท่านั้น"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$p("เมื่อการอัปโหลดเสร็จสมบูรณ์ คุณจำเป็นต้องเลือกสายพันธุ์วัคซีนเพื่อนำมาเปรียบเทียบ"),
                         brrep(2),
                         tags$img(src="app_images/analysisinput.png", width="100%", height="100%"),
                         brrep(2),
                         tags$p("ขั้นตอนการเลือกเริ่มต้นจากการระบุว่าวัคซีนชนิดเชื้อตายนั้นมุ่งเป้าไปที่สายพันธุ์ H1N1, VIC หรือ H3N2 โดยให้เลือกตามความเหมาะสม จากนั้นเมนูแบบดร็อปดาวน์จะแสดงสายพันธุ์วัคซีนที่มีอยู่ภายใต้กลุ่มเป้าหมายที่คุณเลือก เพื่อให้คุณนำไปเปรียบเทียบกันได้ ทั้งนี้ จำนวนตัวเลือกในแต่ละกลุ่มเป้าหมายจะมีการอัปเดตอยู่เรื่อยๆ ตามข้อมูลที่ถูกเพิ่มเข้ามาในฐานข้อมูล"),
                         tags$p("ตัวเลือกเริ่มต้นคือเชื้อ H1N1 สายพันธุ์ A/California/7/2009"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$p("หากต้องการ คุณสามารถเลือกเปลี่ยนวันที่จัดเก็บข้อมูลของคุณได้"),
                         tags$img(src="app_images/dateselection.png", width="100%", height="100%"),
                         tags$p("สิ่งนี้เพียงแค่ช่วยให้การเปรียบเทียบคุณสมบัติทางแอนติเจนของวัคซีนที่พัฒนาจากสายพันธุ์ต่าง ๆ ทำได้ง่ายขึ้นเท่านั้น แต่แทบไม่มีผลกระทบใด ๆ ต่อผลลัพธ์สุดท้ายเลย"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h2("คู่มืออินเทอร์เฟซผลลัพธ์"),
                         brrep(4),
                         tags$p("หน้าแสดงผลลัพธ์แบ่งออกเป็น 4 ส่วน ได้แก่"),
                         tags$p("1. แผนภูมิแอนติเจนิก"),
                         tags$p("2. แผงภาพจำลองโมเลกุลของอีพิโทปกลายพันธุ์"),
                         tags$p("3. แผนภาพอีพิโทปกลายพันธุ์"),
                         tags$p("4. สรุปสถิติข้อมูลที่ผู้ใช้ป้อนเข้ามา"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h4("Antigenicity Plot"),
                         tags$p("แผนภาพนี้แสดงประสิทธิภาพที่คาดการณ์ไว้ของวัคซีนที่คุณเลือก ในการรับมือกับสายพันธุ์ไวรัสเฉพาะที่คุณระบุ โดยอ้างอิงจากลำดับยีนเฮแมกกลูตินิน"),
                         tags$img(src="app_images/antigenicityplotuser.png", width="100%", height="100%"),
                         tags$p("เหนือแผนภาพดังกล่าว จะมีการแสดงสรุปประสิทธิภาพของสายพันธุ์วัคซีนที่คุณเลือก เมื่อเทียบกับสายพันธุ์ไวรัสที่คุณเลือก โดยระบุเป็นค่าการเปลี่ยนแปลงในรูปแบบเปอร์เซ็นต์"),
                         tags$p("ในแผนภาพนี้ เส้นประสีแดงแสดงถึงระดับประสิทธิภาพในอุดมคติตามทฤษฎีที่วัคซีนควรทำได้ ส่วนไวรัสแต่ละสายพันธุ์ที่จัดเก็บอยู่ในฐานข้อมูลจะถูกกระจายอยู่บนแกน X ตามวันที่และฤดูกาลที่เก็บตัวอย่าง โดยประสิทธิภาพของไวรัสแต่ละสายพันธุ์จะแสดงไว้บนแกน Y"),
                         tags$p("ระดับของรูปสามเหลี่ยมสีแดงบ่งบอกว่าวัคซีนที่คุณเลือกไว้มีประสิทธิภาพในการรับมือกับไวรัสสายพันธุ์อื่น ๆ ตลอดช่วงหลายปีที่ผ่านมาได้ดีเพียงใด ดังนั้นหากผลลัพธ์ในแบบจำลองออกมาไม่ดีนัก ก็อย่าเพิ่งผิดหวังไปเลย เพราะโดยปกติแล้ววัคซีนส่วนใหญ่ก็มักจะมีประสิทธิภาพในระดับนี้อยู่แล้ว"),
                         tags$p("เลื่อนเมาส์ไปวางเหนือจุดใดจุดหนึ่งเพื่อดูว่าจุดนั้นแสดงถึงเชื้อไข้หวัดใหญ่สายพันธุ์ใด รวมถึงวันที่เก็บตัวอย่างเชื้อ และประสิทธิภาพของวัคซีนที่คาดการณ์ไว้ในการป้องกันเชื้อสายพันธุ์ดังกล่าว"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h4("แผงภาพจำลองโมเลกุลของอีพิโทปกลายพันธุ์"),
                         tags$img(src="app_images/usermoleculemodel.png", width="100%", height="100%"),
                         tags$p("ส่วนนี้จะสร้างแบบจำลอง 3 มิติเชิงโต้ตอบของโครงสร้างโปรตีนเฮแมกกลูตินิน (hemagglutinin) ที่มีอยู่ โดยจะแสดงตำแหน่งของการกลายพันธุ์ทั้งหมดที่พบในสายพันธุ์ไวรัสที่คุณระบุ (เมื่อเทียบกับลำดับมาตรฐานในฐานข้อมูลของแอปพลิเคชัน) ทั้งนี้ จะแสดงเฉพาะการกลายพันธุ์ที่เกิดขึ้นภายในบริเวณ epitope หลักทั้ง 5 ตำแหน่งเท่านั้น"),
                         tags$p("ปัจจุบันมีโมเดลให้เลือกทั้งหมด 10 แบบ โดยคุณสามารถเลือกได้จากเมนูแบบเลื่อนลงที่อยู่เหนือแผงควบคุม แต่ละตัวเลือกจะระบุสายพันธุ์ของเชื้อไข้หวัดใหญ่ไว้ ตามด้วยชื่อเรียกอย่างเป็นทางการของสายพันธุ์นั้นๆ"),
                         brrep(4),
                         hr(style = "border-top: 2px solid #337ab7;"),
                         brrep(4),
                         tags$h4("แผนภาพอีพิโทปกลายพันธุ์"),
                         tags$img(src="app_images/userepitopeplot.png", width="100%", height="100%"),
                         tags$p("แผนภาพนี้แสดงการกระจายตัวของการกลายพันธุ์ทั้งหมดที่พบในสายพันธุ์ไวรัสของคุณ โดยแบ่งตามตำแหน่งเอพิโทป (epitope) หลัก 5 ตำแหน่ง คือ A ถึง E ซึ่งนำเสนอในรูปแบบแผนภูมิแท่งพื้นฐานที่แสดงจำนวนการกลายพันธุ์ในแต่ละเอพิโทป ยิ่งมีการกลายพันธุ์มากเท่าใด ประสิทธิภาพของวัคซีนก็จะยิ่งลดลงมากขึ้นเท่านั้น เนื่องจากไวรัสีการเปลี่ยนแปลงไปจากสภาวะที่เอื้อต่อการจดจำของภูมิคุ้มกัน (antigenicity)")
                       )
              ),
              tabPanel("Biological Context",
                       tags$style(HTML(
                         "body {
                           margin-right: 150px;
                           margin-left: 150px;
                         }
                         .radio label {
                         white-space: nowrap;
                         }"
                       )),
                       br(),
                       fluidRow(
                         tags$h1("TBD")
                       )
              )
  )
)

# Define server logic ----
server <- function(input, output) {
  
  
  current_subtype_raw <- reactive({
    if (identical(input$vaxtype, "1")) input$uploaded_subtype else input$subtype_choice
  })
  
  current_subtype <- reactive(sub("_ref$", "", current_subtype_raw()))
  who_ref_path <- reactive(paste0("data/04_circulating_strain/WHO_", current_subtype(), "_ref.fasta"))
  
  ## execute code
  result_ready <- reactiveVal(FALSE)
  observeEvent(input$run_pipeline, {
    unlink("result/consensus/draft_segment_4.fasta")
    
    #Assembly+antigenicity
    if (input$radio == "1") {
      req(!is.null(input$fastq_files))
      input_path <- input$fastq_files$datapath
      req(length(input_path) == 1, !is.na(input_path), nzchar(input_path))
      req(file.exists(input_path))
      status <- system2("conda",args = c("run", "--no-capture-output", "-n", "antigenicity_profile","bash", "Flu_assembler.sh", shQuote(input_path)))
      if (status != 0) {
        showNotification("Assembly pipeline failed; inspect the R console.", type = "error")
        return()
      }
    }
    
    #Antigenicity only
    else if (input$radio == "2") {
      req(!is.null(input$fasta_files))
      input_path <- input$fasta_files$datapath
      req(length(input_path) == 1, !is.na(input_path), nzchar(input_path))
      req(file.exists(input_path))
      dir.create("result/consensus", recursive = TRUE, showWarnings = FALSE)
      ok <- file.copy (
        from = input_path,
        to = "result/consensus/draft_segment_4.fasta",
        overwrite =TRUE
      )
      
      if (!ok) {
        showNotification("Sorry, FASTA file copy failed, please check ur server logs", type = "error")
        return()
      }
      
      stats_dir <- file.path(getwd(), "result", "stat")
      dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)
      stats_file <- file.path(stats_dir, "summary_statistics.tsv")
      
      if (!file.exists(stats_file)) {
        dummy_file <- data.frame(
          `genomic segment` = paste0("Segment_", 1:8),
          `Consensus Length` = NA_integer_,
          `Read count` = NA_integer_,
          `Averaged genomic depth` = NA_integer_,
          `N number` = NA_integer_,
          check.names = FALSE
        )
        fwrite(dummy_file, stats_file, sep = "\t")
      }
      
      #status <- system2("conda",args = c("run", "--no-capture-output", "-n", "antigenicity_profile","bash", "Flu_assembler.sh", shQuote(input_path)))
      #if (status != 0) {
      # showNotification("Assembly pipeline failed; inspect the R console.", type = "error")
      #  return()
      #}
    }
    
    result_ready(TRUE)
  }, ignoreInit = TRUE)
  
  ## check subtypes ##
  subtype <- reactive({
    
    file <- "result/consensus/draft_segment_4.fasta"
    req(file.exists(file))
    
    HA_seg <- readDNAStringSet("result/consensus/draft_segment_4.fasta") |> translate_AA()
    nr <- readAAStringSet("data/01_numbering_reference_strain/amino_acid.fasta")
    seqs <- c(HA_seg,nr)
    
    score_vec <- c()
    for (u in c(2:4)) {
      alm <- pwalign::pairwiseAlignment(seqs[[1]], seqs[[u]], substitutionMatrix=BLOSUM100) |> score()  
      score_vec <- c(score_vec,alm)
    }
    
    max_score <- which.max(score_vec)
    if (max_score == 1) {
      type <- "H1N1"      
    } else if (max_score == 2){
      type <- "VIC"
    } else{
      type <- "H3N2"
    }
    
    type
    
  })
  
  ## select virus strain ##
  output$vax_strain_ui <- renderUI({
    req(input$vaxtype == "2", current_subtype_raw())
    path <- switch(
      current_subtype(),
      "H1N1" = "data/02_vaccine_strain/H1N1.fasta",
      "VIC" = "data/02_vaccine_strain/VIC.fasta",
      "H3N2" = "data/02_vaccine_strain/H3N2.fasta",
      "H1N1_ref" = "data/02_vaccine_strain/H1N1_ref.fasta",
      "H3N2_ref" = "data/02_vaccine_strain/H3N2_ref.fasta",
      "VIC_ref" = "data/02_vaccine_strain/VIC_ref.fasta"
    )
    
    vax_headers <- get_fasta_headers(path)
    headers <- vax_headers$headers
    years <- vax_headers$years
    selectInput(
      inputId = "vaccine_strain",
      label = "Vaccine Strain to Compare",
      choices = 
        if (grepl("ref", path, fixed=TRUE)) {setNames(headers, years)} else {headers},
      width = "100%")
    
  })
  
  ref_headers_df <- reactive ({
    req(file.exists(who_ref_path()))
    hrds <- names(readAAStringSet(who_ref_path()))
    rows <- lapply(hrds, function(h) {
      parts <- strsplit(h,"|",fixed=TRUE)[[1]]
      if (length(parts) < 5) return(NULL)
      yrs <- trimws(strsplit(parts[5],",",fixed=TRUE)[[1]])
      yrs <- yrs[nzchar(yrs) & !is.na(yrs)]
      if (length(yrs) == 0) return(NULL)
      data.frame(header=h, year=yrs, stringsAsFactors = FALSE)
      })
      rows <- Filter(Negate(is.null), rows)
      if (length(rows)==0) {
        return(data.frame(header=character(),year=character(),stringsAsFactors = FALSE))
      }
      do.call(rbind,rows)
  })
  
  selected_ref_strains <- reactive ({
    df <- ref_headers_df()
    years <- sort(unique(df$year[!is.na(df$year)]),decreasing=TRUE)
    ids <- paste0("year_choices_",gsub("[^A-Za-z0-9]","_",years))
    unlist(unique(lapply(ids,function(id) input[[id]]),use.names = FALSE))
  })
  
  output$ref_vaxstrain_ui <- renderUI({
    df <- ref_headers_df()
    years <- sort(unique(df$year[!is.na(df$year)]), decreasing = TRUE)
    make_year_accordion <- function(y) {
      strains <- unique(df$header[df$year == y])
      collapse_id <- paste0("year_collapse_", gsub("[^A-Za-z0-9]", "_", y))
      input_id <- paste0("year_choices_", gsub("[^A-Za-z0-9]", "_", y))
      div(class = "accordion-item",
          h2(class = "accordion-header",
             tags$button(
               type = "button", class = "accordion-button collapsed", style = "font-size:0.95rem;font-weight:500;",
               `data-bs-toggle` = "collapse", `data-bs-target` = paste0("#", collapse_id), `aria-expanded` = "false", `aria-controls` = collapse_id,
               tags$input(
                 type = "checkbox", class = "me-2",
                 onclick = paste0("event.stopPropagation();", "document.querySelectorAll('#", collapse_id, " input[type=checkbox]').forEach(cb => {", " cb.checked=this.checked;", " cb.dispatchEvent(new Event('change',{bubbles:true}));", "});")
               ), y)),
          div(id = collapse_id,
              class = "accordion-collapse collapse",
              `aria-labelledby` = paste0("heading_", collapse_id),
              div(class = "accordion-body",
                  div(style = "overflow-wrap: anywhere; word-break: break-word;",
                  checkboxGroupInput(
                    inputId = input_id,
                    label = NULL,
                    choices = setNames(strains, strains),
                    inline = FALSE
                  )))))
    }
    div(class = "accordion", lapply(years, make_year_accordion))
  })

  
  multiseq_input <- reactive({
    req(current_subtype())
    inputuser_seqset <- NULL
    if (input$radio == "1") {
      if (isTRUE(result_ready()) && file.exists("result/consensus/draft_segment_4.fasta")) {
        inputuser_dna <- readDNAStringSet("result/consensus/draft_segment_4.fasta")
        names(inputuser_dna) <- "sample"
        inputuser_seqset <- translate_AA(inputuser_dna)
      }
    } else if (input$radio == "2" && !is.null(input$fasta_files)) {
      req(file.exists(input$fasta_files$datapath))
      dna <- readDNAStringSet(input$fasta_files$datapath)
      aa_list <- lapply(seq_along(dna),function(i) {
        aa<-translate_AA(dna[i])
        names(aa) <- names(dna)[i]
        aa
      })
      inputuser_seqset <- do.call(c,aa_list)
    }
    ref_seqs <-NULL
    ref_ids <- selected_ref_strains()
    if (length(ref_ids) > 0 && file.exists(who_ref_path())) {
      allref_seqs <- readAAStringSet(who_ref_path())
      ref_seqs <- allref_seqs[ref_ids]
    }
    output<-do.call(c,Filter(Negate(is.null),list(inputuser_seqset,ref_seqs)))
    validate(need(length(output) >0, "Upload a FASTA file, and/or tick at least one WHO reference strain."))
    output
  })
  
  
  ## prediction ##
  
  pred <- reactive({
    type <- current_subtype()
    
    # Target
    if (identical(input$vaxtype, "1")) {
      req(input$vax_fastafiles)
      vaccine_strain <- readAAStringSet(input$vax_fastafiles$datapath) [1]
    } else {
      vax_id <- input$vaccine_strain
      vacx <- readAAStringSet(paste0("data/02_vaccine_strain/",current_subtype_raw(),".fasta"))
      vax_id_clean <- sub("^>", "", vax_id)
      vaccine_strain <- vacx[vax_id_clean]
    }
    names(vaccine_strain) <- "reference"
    
    # Circulating strain
    cir_strain <- readAAStringSet(paste0("data/04_circulating_strain/",type,".fasta"))
    cir_strain <- cir_strain[sample(length(cir_strain), 100)]
    
    if (input$radio =="1") {
      req(result_ready(), file.exists("result/consensus/draft_segment_4.fasta"))
    }
    req(multiseq_input())
    selected_names <- names(multiseq_input())
    per_virus <- lapply(selected_names, function(h) {
      one <- multiseq_input()[h]
      names(one) <- h
      predict_antigenicity(one, h, vaccine_strain, cir_strain, type, input$date1)
    })
    names(per_virus) <- selected_names
    
    ant <- do.call(rbind, lapply(per_virus, `[[`, "ant"))
    selected_names <- names(multiseq_input())
    stripped <- sub("\\|unassigned$","",ant$type)
    is_selected <- stripped %in% names(multiseq_input())
    ant <- ant[is_selected | !duplicated(ant$type),]
    ecount <- setNames(lapply(per_virus, function(x) x$ecount[[1]]), selected_names)
    epi <- setNames(lapply(per_virus, function(x) x$epi[[1]]), selected_names)
    result <- list(ant=ant,ecount=ecount,epi=epi)
    
    result
    
  })
  
  
  clicked_strain_user <- reactive({
    
    d <- event_data("plotly_click", source = "A_user")  # optional: add `source` for isolation
    if (is.null(d)) return(names(pred()$ecount)[1]) # default
    strain <- d$customdata
    strain
    
  })
  
  ###
  clicked_epitope_user <- reactive({
    d <- event_data("plotly_click", source = "B_user")  # optional: add `source` for isolation
    if (is.null(d)) return("A") # default
    epitope <- d$customdata[1]
    epitope
    
  })
  
  ###
  output$demo_report_user <- renderUI({
    
    req(result_ready()) 
    
    demo_df <- pred()$ant
    demo_df$group <- ifelse(demo_df$type == "sample|unassigned","samples","Circulating strains")
    
    E <- round(unique(0.53-demo_df[demo_df$type == clicked_strain_user(),2]),3)*100
    result <- E
    #result <- if (E <= 100) E else 100
    if (current_subtype() == "H1N1") {
      max_score = "0.53 (53%)"
    } else if (current_subtype() == "H3N2") {
      max_score = "0.47 (47%)"
    } else {
      max_score = "0.68 (68%)"
    }
    vax_label <- if (identical(input$vaxtype, "1")) input$vax_fastafiles$name else input$vaccine_strain
    HTML(paste0("Vaccine efficacy of ",clicked_strain_user(),
                " compared with vaccine ", vax_label," strain is reduced by ",result," percent
                <br><br>Note: don't be alarmed by the low percentage, the maximum efficacy ie. a perfect match is ", max_score,
                "<br><br>Tip: if your red triangle is higher than the grey dots (circulating strains) at the same time period, that means your selected vaccine would have worked better if your inputted virus was circulating at the time"))
  })
  
  
  ##plot antigencity
  plot_antigenicity_user_object <- reactive ({
    req(result_ready()) 
    demo_df <- pred()$ant
    type_chr <- as.character(demo_df$type)
    stripped <- sub("\\|unassigned$", "", demo_df$type)
    ref_ids <- selected_ref_strains()
    in_ids <- function(ids) type_chr %in% ids | stripped %in% ids
    is_ref <- in_ids(ref_ids) | vapply(type_chr, function(t) any(nchar(ref_ids) > 2 & nchar(t) > 2 &(startsWith(t, ref_ids) | startsWith(ref_ids, t))), logical(1))
    demo_df$group <- dplyr::case_when(in_ids(setdiff(names(multiseq_input()), ref_ids)) ~ "Sample",is_ref ~ "Selected reference",TRUE ~ "Circulating strains from GISAID database")
    ref_date <- as.Date(input$date1)
    if (length(ref_date) ==1 && !is.na(ref_date)) {
      demo_df$date[demo_df$group == "Selected reference"] <- ref_date
    }
    vax_label <- if (identical(input$vaxtype, "1")) input$vax_fastafiles$name else input$vaccine_strain
    vax_labelnofasta <- tools::file_path_sans_ext(vax_label)
    p <- demo_df |> ggplot(aes(date,E,
                               color=group,shape=group,
                               text = paste(
                                 "Date:", date,
                                 "<br>Name:", type,
                                 "<br>Vaccine efficacy:", round(E, 2)
                               ),customdata = type))+
      geom_point(alpha=0.7,size=3)+
      geom_hline(yintercept=0.53, linetype="dashed", 
                 color = "green")+
      geom_hline(yintercept=0, linetype="dashed", 
                 color = "red")+
      scale_colour_manual(values = c("Sample" = "red","Selected reference" = "blue","Circulating strains from GISAID database" = "grey"))+
      scale_shape_manual(values = c("Sample" = 17,"Selected reference" = 15,"Circulating strains from GISAID database" = 16))+
      scale_x_date(
        date_breaks = "3 month",
        date_labels = "%Y-%m"
      )+
      labs(color = "", shape = "", title = paste0("Vaccine Efficacy of ", vax_labelnofasta, " against input and circulating viruses"))+
      ylab("Vaccine efficacy (x100 for %)")+
      xlab("Date (Year-month)")+
      theme_minimal()+
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
            plot.title = element_text(hjust = 0.5,face = "bold"))
    interactive_plot <- ggplotly(p, tooltip = "text",source = "A_user") |>
      event_register("plotly_click") |>
      layout(
        title = list(
          text = paste0(
            "<span style='font-size:16px'>Vaccine Efficacy of</span><br>", 
            "<span style='color:red;font-size:",min(60,floor(1385/min(nchar(vax_label),49))),"px;font-weight:bold'>",
            gsub("(.{49})(?=.)", "\\1<br>", vax_label,perl = TRUE),
            "</span><br><span style='font-size:16px'>against input and circulating viruses</span>"
          ),
          x=0.5,xanchor="center",
          y=1,yanchor="top",yref="container",
          automargin=TRUE,
          pad=list(t=40),
          font=list(size=40)
        ),
        margin=list(t=0),
        legend = list(
          orientation = "v",   # vertical legend
          x = 0.05,            # distance from left (0 = far left, 1 = far right)
          y = 0.05,            # distance from bottom (0 = bottom, 1 = top)
          xanchor = "left",
          yanchor = "bottom",
          bgcolor = "rgba(255,255,255,0.6)", # semi-transparent background
          bordercolor = "black",
          borderwidth = 1
        )
      )
    list(interactive = interactive_plot, raw=p)
  })
  
  output$plot_antigencity_user <- renderPlotly({
    plot_antigenicity_user_object()$interactive
  })
  
  plot_epitope_ratio_user_object <- reactive ({
    req(result_ready(),input$selected_virus) 
    strain <- paste0(input$selected_virus, "|unassigned")
    dx <- pred()$ecount[[input$selected_virus]]
    props <- as.numeric(unlist(dx$mutations))
    den <- as.numeric(unlist(dx$length))
    if (length(den) != length(props) || all(is.na(den)) || all(den == 1, na.rm = TRUE)) {
      epitope_ranges <- switch(current_subtype(),"H1N1"=H1N1_idx,"H3N2"=H3N2_idx,"VIC"  = VIC_idx)
      den <- sapply(as.character(dx$epitopes), function(e) {
        if (!is.null(epitope_ranges[[e]])) length(unique(epitope_ranges[[e]])) else 1
      })
    }
    # Plot
    plot_ly(
      x = as.character(dx$epitopes),
      y = props/den,
      customdata = as.character(dx$epitopes),
      type = 'bar',
      marker = list(color = '#4C78A8'),
      source = "B_user"
    ) %>%
      event_register("plotly_click") %>%     
      layout(
        xaxis = list(title = "Epitope"),
        yaxis = list(title = "Proportion of Mutations per epitope"),
        plot_bgcolor = '#ffffff',   # plot area white
        paper_bgcolor = '#ffffff',  # outside plot white
        font = list(size = 12),
        bargap = 0.3
      )
  })
  
  
  output$plot_epitope_ratio_user <- renderPlotly({
    plot_epitope_ratio_user_object()
  })
  
  plot_epitope_user_object <- reactive ({
    req(result_ready(),input$selected_virus) 
    strain <- paste0(input$selected_virus, "|unassigned")
    dx <- pred()$ecount[[input$selected_virus]]
    # Plot
    plot_ly(
      x = as.character(dx$epitopes),
      y = as.numeric(dx$mutations),
      customdata = as.character(dx$epitopes),
      type = 'bar',
      marker = list(color = '#4C78A8'),
      source = "B_user"
    ) %>%
      event_register("plotly_click") %>%     
      layout(
        xaxis = list(title = "Epitope"),
        yaxis = list(title = "Number of Mutations"),
        plot_bgcolor = '#ffffff',   # plot area white
        paper_bgcolor = '#ffffff',  # outside plot white
        font = list(size = 12),
        bargap = 0.3
      )
  })
  
  
  output$plot_epitope_user <- renderPlotly({
    plot_epitope_user_object()
  })
  
  
  #Set up pairwise alignment logic
  
  alignment_prep <- reactive({
    req(result_ready())
    
    if (identical(input$vaxtype, "1")) req(input$vax_fastafiles) else req(input$vaccine_strain)
    
    #Sample sequence
    file <- "result/consensus/draft_segment_4.fasta"
    req(file.exists(file))
    
    sample_AA <- translate_AA(readDNAStringSet("result/consensus/draft_segment_4.fasta"))
    names(sample_AA) <- "sample"
    
    #Target
    type <- current_subtype()
    if (identical(input$vaxtype, "1")){
      reference_AA <- readAAStringSet(input$vax_fastafiles$datapath) [1]
    } else {
      req(file.exists(file.path("data/02_vaccine_strain",paste0(current_subtype(), ".fasta"))))
      vacx <- readAAStringSet(paste0("data/02_vaccine_strain/",current_subtype(),".fasta"))
      vax_ids <-sub(">","",input$vaccine_strain)
      idx <- match(vax_ids, names(vacx))
      validate(need(!is.na(idx), paste("Selected vaccine strain (", vax_ids, ") not found")))
      reference_AA <- vacx[idx]
    }
    names(reference_AA) <- "reference"
    
    #pairwise alignment
    alignment <- pwalign::pairwiseAlignment(
      pattern = sample_AA[[1]],
      subject = reference_AA[[1]],
      type = "global",
      substitutionMatrix = "BLOSUM62",
      gapOpening = 10,
      gapExtension = 0.5
    )
    
    aligndpair <- c(
      pwalign::alignedPattern(alignment),
      pwalign::alignedSubject(alignment)
    )
    
    names(aligndpair) <- c("User Input", "Selected Vaccine")
    
    aligndpair
    
  })
  
  msa_align <- reactive ({
    req(multiseq_input())
    if (identical(input$vaxtype, "1")) req(input$vax_fastafiles) else req(input$vaccine_strain)

    if (input$vaxtype == "1") {
      vaccine_AA <- readAAStringSet(input$vax_fastafiles$datapath) [1]
    } else {
      vaxid_clean <- sub("^>","",input$vaccine_strain)
      vaccine_AA <- readAAStringSet(paste0("data/02_vaccine_strain/",current_subtype_raw(),".fasta"))[vaxid_clean]
    }
    names(vaccine_AA) <- "Selected vaccine"
    
    virus_seqs <- do.call(c, c(list(vaccine_AA), multiseq_input()))
    
    temp_in <- tempfile(fileext = ".fasta")
    temp_out <- tempfile(fileext = ".fasta")
    writeXStringSet(virus_seqs, temp_in)
    system2("conda", c("run","--no-capture-output","-n","antigenicity_profile","muscle","-align",temp_in,"-output",temp_out))
    msa_alignresult<-readAAStringSet(temp_out)
    return(msa_alignresult)
  })
  
  observeEvent(
    list(input$fastq_files, input$fasta_files, input$vax_fastafiles,
         input$vaccine_strain, input$radio, input$vaxtype,
         input$uploaded_subtype, input$subtype_choice),
    result_ready(FALSE),
    ignoreInit = TRUE
  )
  
  #cir_strain = user-selected circulating strain sequence
  #vaccine_strain = user-selected vaccine strain
  #
  output$alignment <- renderMsaR({
    align <- msa_align()
    msaR(align,
         menu = TRUE,
         overviewbox = TRUE,
         colorscheme = "taylor",
         height = "500px",
         seqlogo = FALSE)
  })
  
  mismatch_pos <- reactive({
    req(input$selected_virus)
    aligned <- msa_align()
    user_input <- strsplit(as.character(aligned[[input$selected_virus]]),"")[[1]]
    vaccine <- strsplit(as.character(aligned[["Selected vaccine"]]),"")[[1]]
    vax_pos <- cumsum(vaccine != "-")
    keep <- vaccine !=user_input
    vax_pos[keep]
  })
  
  mismatches <- reactive({
    req(input$selected_virus)
    aligned <- msa_align()
    selected_virus <- input$selected_virus
    compute_mismatches(aligned, selected_virus)
  })
  
  output$mismatches <- renderText({
    mismatches()
  })
  
  mismatch_loc <- reactive ({
    req(input$selected_virus)
    aligned <- msa_align()
    selected_virus <- input$selected_virus
    subtype <- current_subtype()
    compute_mismatch_loc(aligned, selected_virus, subtype)
  })
  
  
  output$mismatches_sorted <- renderText({
    mismatch_loc()
  })
  
  output$mol_user <- renderR3dmol({
    
    req(result_ready(),input$selected_virus)
    highmode <- input$highlighter
    if (is.null(highmode)) highmode <- "1"
    
    #type <- subtype()
    epitope <- clicked_epitope_user()
    
    #gather the locations of mutations
    epitope_ranges <- switch(current_subtype(), "H1N1" = H1N1_idx, "H3N2" = H3N2_idx, "VIC" = VIC_idx)
    if (highmode == "1" || highmode == "2") {
      mutantpos <- mismatch_pos()
    } else {
      mutantpos <- intersect(mismatch_pos(), epitope_ranges[[epitope]]) 
    }
    strain <- paste0(input$selected_virus, "|unassigned")
    
    idx <- pred()$epi[strain][[1]]
    
    
    # Read your legacy-format PDB file
    pdb_file <- file.path("data/03_tmp/",paste0(input$protein_file,".pdb"))
    pdb <- bio3d::read.pdb(pdb_file)
    pdb_trim <- trim.pdb(pdb, chain = c("A","B","C","D","E","F"))
    pdb_text <- paste(capture.output(write.pdb(pdb_trim)), collapse = "\n")  
    
    pdb_lines <- pdb_trim$atom
    pdb_text <- paste0(
      apply(pdb_lines, 1, function(row) {
        sprintf("ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00           %2s",
                as.integer(row["eleno"]), row["elety"], row["resid"],
                row["chain"], as.integer(row["resno"]),
                as.numeric(row["x"]), as.numeric(row["y"]), as.numeric(row["z"]),
                row["elety"])
      }),
      collapse = "\n"
    )
    
    if (current_subtype() == "H1N1") {
      A<-c(141,142,143,162,163,171,172,173,174,177,180)#Epitope Site A
      B<-c(170,173,185,186,190,202,206,210,211,212)#Epitope Site B
      C<-c(186,187,188,189,190,220,222,223,224,225,237,252,253,255,256,257)#Epitope Site C
      D<-c(137,138,141,151,154,156,157,158,159,200,222,238)#Epitope Site D
      E<-c(90:94)#Epitope Site E
    } else if (current_subtype()  == "H3N2") {
      A <- c(122,128,44,96,57,124,129,45,102,59,126,155,46,103,62,130,156,47,117,63,131,157,48,121,67)
      B <- c(132,158,50,167,75,133,159,51,170,78,135,160,53,171,80,137,163,54,172,81,138,165,273,173,82)
      C <- c(140,186,275,174,83,142,187,276,175,86,143,188,278,176,87,144,189,279,177,88,145,190,280,179,91)
      D <- c(146,192,294,182,92,150,193,297,201,94,152,194,299,203,109,168,196,300,207,260,197,304,208,261)
      E <- c(198,305,209,262,307,212,265,308,213,309,214,310,215,311,216,312,217,218,219,226,227,228,229,230,238,240,242,244,246,247,248)
    } else {
      A<-c(121,122,123,125,126,134,135,136,137,139,141,142,144,146,147,148,149,150,151,155,157,177)
      B<-c(127,129,133,160,161,162,163,164,165,166,168,172,174,196,197,198,199,200,202,203,204,206,207,208,209)
      C<-c(34,35,36,37,38,39,40,289,291,292,293,294,309,315,317,318,320,321,323,324,325,326,327)
      D<-c(93,101,102,116,120,176,179,180,182,183,184,185,186,187,188,190,212,214,218,219,220,223,224,225,226,227,228,229,230,233,242,243,244,245,246,254,255,256,257,258)
      E<-c(42,44,48,56,58,59,63,71,73,75,77,78,79,80,83,84,85,88,89,91,108,273,276,277,280)
    }
    
    viewer <- r3dmol() %>%
      m_add_model(data = pdb_text, format = "pdb") %>% 
      m_set_style(sel = m_sel(chain = c("A","B","C","D","E","F")),
                  style = m_style_cartoon(color = "lightgray")) %>%
      m_zoom_to()
    
    if (highmode == "2") {
      viewer <- viewer %>%
        m_set_style(sel = m_sel(chain="A", resi = mutantpos),
                    style = m_style_sphere(color = "red",radius = 1)) %>%
        m_set_style(sel = m_sel(resi = A),style = m_style_cartoon(color = "orange")) %>% #Epitope Site A
        m_set_style(sel = m_sel(resi = B),style = m_style_cartoon(color = "yellow")) %>% #Epitope Site B
        m_set_style(sel = m_sel(resi = C), style = m_style_cartoon(color = "green")) %>% #Epitope Site C
        m_set_style(sel = m_sel(resi = D), style = m_style_cartoon(color = "blue")) %>% #Epitope Site C
        m_set_style(sel = m_sel(resi = E),style = m_style_cartoon(color = "purple")) #Epitope Site E
    } else if (highmode == "3") {
      highlight_map <- c("A"="orange", "B"="yellow","C"="green", "D"="blue","E"="purple")
      selected_epi <- switch(epitope, "A"=A, "B"=B, "C"=C, "D"=D, "E"=E)
      viewer <- viewer %>%
        m_set_style(sel=m_sel(resi = selected_epi,chain = "A"), style=m_style_cartoon(color=unname(highlight_map[epitope])))
    }
    
    if (length(mutantpos) > 0) {
      viewer <- viewer%>%
        m_set_style(sel = m_sel(chain="A", resi = mutantpos),style=m_style_sphere(color="red", radius=1))%>%
        m_add_res_labels(
          m_sel(resi = mutantpos,chain = "A"),
          style = m_style_label(inFront = T,font = list(size = 6),
                                backgroundOpacity = 0.7,
                                fontColor = "white",showBackground = T,
                                alignment = "bottomRight")
        )
    }
    
    viewer
    
  })
  
  ## sunnary statistics
  output$segment_summary_usr <- renderDataTable({
    req(result_ready()) 
    mydf <- fread("result/stat/summary_statistics.tsv",header=T)
    datatable(mydf,
              extensions = 'Buttons',
              options = list(
                dom = 'Bfrtip',   # show buttons
                buttons = c('copy', 'csv', 'excel'),
                pageLength = 4
              ))
    
  })
  
  
  
  
  ##################################################################
  
  
  output$segment_summary <- renderDataTable({
    
    mydf <- data.frame(
      `genomic segment` = paste0("Segment_", 1:8),
      `Consensus Length` = sample(1000:2000, 8, replace = TRUE),
      `Read count` = sample(100:500, 8, replace = TRUE),
      `Averaged genomic depth` = sample(1000:5000, 8, replace = TRUE),
      `N number` = sample(10:50, 8, replace = TRUE)
    )
    
    
    datatable(mydf,
              extensions = 'Buttons',
              options = list(
                dom = 'Bfrtip',   # show buttons
                buttons = c('copy', 'csv', 'excel'),
                pageLength = 4
              ))
    
  })
  
  
  
  clicked_strain <- reactive({
    
    d <- event_data("plotly_click", source = "A")  # optional: add `source` for isolation
    if (is.null(d)) return("Demo_sample") # default
    strain <- d$customdata
    strain
    
  })
  
  output$num_epitope <- renderText({
    paste0(clicked_epitope()," epitope changes \n in ",clicked_strain())
  })
  
  
  output$demo_report <- renderText({
    
    demo_df <- fread("data/03_tmp/demo_antigenicty.tsv")
    demo_df$group <- ifelse(demo_df$type == "Demo_sample","Demo samples","Circulating strains")
    
    E <- round(unique(0.53-demo_df[demo_df$type == clicked_strain(),2]),3)*100
    
    paste0("Vaccine efficacy of ",clicked_strain(),"\n",
           "compared with A/Victoria/2570/2019 strain is reduced by ",E," percent")
  })
  
  
  clicked_epitope <- reactive({
    d <- event_data("plotly_click", source = "B")  # optional: add `source` for isolation
    if (is.null(d)) return("A") # default
    epitope <- d$customdata[1]
    epitope
    
  })
  
  
  output$plot_antigencity <- renderPlotly({
    
    demo_df <- fread("data/03_tmp/demo_antigenicty.tsv")
    demo_df$group <- ifelse(demo_df$type == "Demo_sample","Demo samples","Circulating strains from GISAID database")
    p <- demo_df |> ggplot(aes(date,E,
                               color=group,shape=group,
                               text = paste(
                                 "Date:", date,
                                 "<br>Name:", type,
                                 "<br>Vaccine efficacy:", round(E, 2)
                               ),customdata = type))+
      geom_point(position = position_dodge(width = .9),alpha=0.7,size=3)+
      geom_hline(yintercept=0.53, linetype="dashed", 
                 color = "red")+
      scale_colour_manual(values = c("grey","red"))+
      scale_x_date(
        date_breaks = "3 month",
        date_labels = "%Y-%m"
      )+
      labs(color="",shape="")+
      ylab("Vaccine efficacy ((u - v)/u)")+
      xlab("Date (Year-month)")+
      theme_minimal()+
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
            plot.title = element_text(hjust = 0.5, face = "bold"))
    
    ggplotly(p, tooltip = "text",source = "A") |>
      layout(
        legend = list(
          orientation = "v",   # vertical legend
          x = 0.05,            # distance from left (0 = far left, 1 = far right)
          y = 0.05,            # distance from bottom (0 = bottom, 1 = top)
          xanchor = "left",
          yanchor = "bottom",
          bgcolor = "rgba(255,255,255,0.6)", # semi-transparent background
          bordercolor = "black",
          borderwidth = 1
        )
      )
    
  })
  
  
  output$plot_epitope <- renderPlotly({
    
    strain <- clicked_strain()
    epitopes <- c("A", "B", "C", "D", "E")
    mutations <- round(runif(5,min = 0,max = 5))
    
    # Plot
    fig <- plot_ly(
      x = epitopes,
      y = mutations,
      customdata = epitopes,
      type = 'bar',
      marker = list(color = '#4C78A8'),
      source = "B"
    ) %>%
      layout(
        xaxis = list(title = "Epitope"),
        yaxis = list(title = "Number of Mutations"),
        plot_bgcolor = '#ffffff',   # plot area white
        paper_bgcolor = '#ffffff',  # outside plot white
        font = list(size = 12),
        bargap = 0.3
      )
    
    fig
  })
  
  output$mol <- renderR3dmol({
    
    epitope <- clicked_epitope()
    
    # Read your legacy-format PDB file
    pdb_file <- file.path("data/03_tmp/",paste0(input$protein_file,".pdb"))
    pdb <- bio3d::read.pdb(pdb_file)
    pdb_trim <- trim.pdb(pdb, chain = c("A","B","C","D","E","F"))
    pdb_text <- paste(capture.output(write.pdb(pdb_trim)), collapse = "\n")  
    
    pdb_lines <- pdb_trim$atom
    pdb_text <- paste0(
      apply(pdb_lines, 1, function(row) {
        sprintf("ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00           %2s",
                as.integer(row["eleno"]), row["elety"], row["resid"],
                row["chain"], as.integer(row["resno"]),
                as.numeric(row["x"]), as.numeric(row["y"]), as.numeric(row["z"]),
                row["elety"])
      }),
      collapse = "\n"
    )
    
    
    # Visualize it
    idx <- list("A"=c(132,133,134,135),
                "B"=c(54,155,156,157,160),
                "C"=c(38,40,41,43,44,45),
                "D"=c(89,94,95,96,113,117,163),
                "E"=c(258,259,260,261,263,267))
    
    r3dmol() %>%
      m_add_model(data = pdb_text, format = "pdb") %>% 
      m_set_style(sel = m_sel(chain = c("A","B","C","D","E","F")),
                  style = m_style_cartoon(color = "lightgray")) %>%
      m_zoom_to() %>%
      m_set_style(sel = m_sel(chain="A", resi = idx[[epitope]]),
                  style = m_style_sphere(color = "red",radius = 1)) %>%
      m_add_res_labels(
        m_sel(
          resi = idx[[epitope]],
          chain = "A"
        ),
        style = m_style_label(inFront = T,font = list(size = 6),
                              backgroundOpacity = 0.7,
                              fontColor = "white",showBackground = T,
                              alignment = "bottomRight")
      )
    
  })
  
  output$protein_analysis_user <- renderUI({
    req(result_ready())
    
    selectInput(inputId = "protein_file",
                label = "Choose Protein Model to Visualise Mutations On:",
                list("H1N1" = "3LZG",
                     "H3N2" = "6CEX",
                     "Influenza B" = "3BT6"),
                width = 999)
  })
  
  output$vaxvirus_selector_ui <- renderUI({
    req(result_ready())
    selectInput("selected_virus",
                "Select virus to compare against vaccine:",
                choices = names(multiseq_input()),
                selected = names(multiseq_input())[1],
                width="100%")
  })
  
  
  ## clicking on the export button will generate a pdf file 
  ## containing all stored plots and tables
  output$export = downloadHandler(
    filename = function() {"report.pdf"},
    content = function(file) {
      
      antigenicityplot_path <- tempfile(fileext = ".png")
      ggplot2::ggsave(filename=antigenicityplot_path, plot=plot_antigenicity_user_object()$raw, width=11.7, height=8.3,dpi=300)
      antigenicityplot_page <- magick::image_blank(width = 800, height = 1200, color = "white")
      antigen_plot_image <- magick::image_resize(magick::image_read(antigenicityplot_path), "800x600") 
      antigenicityplot_page <- magick::image_composite(antigenicityplot_page, antigen_plot_image, gravity="northwest",offset="+0+50")
      all_pages <- antigenicityplot_page
      
      virus_names <- names(multiseq_input())
      aligned_msa <- msa_align()
      vax_label <- if (identical(input$vaxtype, "1")) input$vax_fastafiles$name else input$vaccine_strain
      vax_labelnofasta <- tools::file_path_sans_ext(vax_label)
      
      max_score <- switch(current_subtype(), "H1N1"="0.53 (53%)","H3N2"="0.47 (47%)", "0.68 (68%)")
      
      for (virus in virus_names) {
        demo_df <- pred()$ant
        demo_df$group <- ifelse(grepl("\\|unassigned$", demo_df$type),"sample","Circulating strains")
        
        E <- round(unique(0.53-demo_df[demo_df$type == virus,2]),3)*100
        
        demo_report_user_raw <- paste0("Vaccine efficacy of ",virus,
                                       " compared with ", vax_labelnofasta," strain is reduced by ",E," percent
           \nNote: don't be alarmed by the low percentage, the maximum efficacy ie. a perfect match is ", max_score,".\n\nAmino Acid Differences/Mismatches: ",
                                       compute_mismatches(aligned_msa,virus), ".\n\nSorted Amino Acid Differences/Mismatches by Epitope:\n",
                                       compute_mismatch_loc(aligned_msa, virus, current_subtype()))
        
        demo_report_user_text <- paste(sapply(strsplit(demo_report_user_raw, "\n")[[1]], function(line) stringr::str_wrap(line, width=80)), collapse="\n")
        text_page <- magick::image_blank(width = 800, height = 1200, color = "white")
        text_page <- magick::image_annotate(text_page, demo_report_user_text, size=14, font="Courier", gravity="northwest", location="+40+40")
        all_pages <- c(all_pages, text_page)
        
        align1 <- strsplit(as.character(aligned_msa[[virus]]),"")[[1]]
        align2 <- strsplit(as.character(aligned_msa[["Selected vaccine"]]),"")[[1]]
        length_align <- length(align1)
        identical_align <- sum(align1 == align2 & align1 != "-")
        gap_align <- sum(align1 == "-" | align2 == "-")
        header <- sprintf("Alignment: %s vs %s\n\nIdentity: %d/%d (%d%%)  |  Gaps: %d/%d (%d%%)\n\n", virus, vax_label, identical_align, length_align, round(identical_align/length_align*100), gap_align, length_align, round(gap_align/length_align*100))
        results <- character(0)
        position1 <- 1
        position2 <- 1
        width<- 60
        for (i in seq(1, length_align, by = width)) {
          end_index <- min(i + width - 1, length_align)
          c1 = align1[i:end_index]
          c2 = align2[i:end_index]
          len1 = sum(c1 != "-")
          len2 = sum(c2 != "-")
          start1 <-position1
          end1 <- if (len1 > 0) position1 + len1 -1 else position1
          start2 <-position2
          end2 <- if (len2 > 0) position2 + len2 -1 else position2
          if (len1 > 0) position1 <- end1 + 1
          if (len2 > 0) position2 <- end2 +1
          symbols <- ifelse(c1 == "-" | c2 == "-", " ", ifelse(c1 == c2, "|", "+"))
          query_line <-sprintf("Query   %-4d %s %d", start1, paste(c1, collapse=""), end1)
          match_line <-sprintf("             %s", paste(symbols, collapse=""))
          subject_line <-sprintf("Subject %-4d %s %d", start2, paste(c2, collapse=""), end2)
          results <- c(results, query_line, match_line, subject_line, "")
        }
        alignment_text <-paste0(header, paste(results, collapse="\n"))
        alignment_page <-magick::image_blank(width = 800, height = 1200, color = "white")
        alignment_page <- magick::image_annotate(alignment_page, alignment_text, size=14, font="Courier", gravity="northwest", location="+40+40")
        all_pages <- c(all_pages, alignment_page)
        
        strain <- paste0(virus, "|unassigned")
        dx <- pred()$ecount[[virus]]
        if (is.null(dx)) next
        props <- as.numeric(dx$mutations)
        den <- as.numeric(dx$length)
        if (length(den) != length(props) || all(is.na(den)) || all(den == 1, na.rm = TRUE)) {
          epitope_ranges <- switch(current_subtype(),"H1N1"=H1N1_idx,"H3N2"=H3N2_idx,"VIC"  = VIC_idx)
          den <- vapply(as.character(dx$epitopes), function(e) {
            r <- epitope_ranges[[e]]
            if (!is.null(r)) length(unique(r)) else 1L
          }, numeric(1))
        }
        ep_plot <- plot_ly(
          x = as.character(dx$epitopes),
          y = as.numeric(dx$mutations),
          customdata = as.character(dx$epitopes),
          type = 'bar',
          marker = list(color = '#4C78A8')
        ) |>
          layout(title = list(text = paste0("Number of Mutations per Epitope<br>", gsub("(.{50})(?=.)", "\\1<br>", virus, perl = TRUE)),font = list(size = 12)),
                 margin = list(t = 100),
                 xaxis = list(title = "Epitope"),
                 yaxis = list(title = "Number of Mutations"),
                 plot_bgcolor = '#ffffff',   # plot area white
                 paper_bgcolor = '#ffffff',  # outside plot white
                 font = list(size = 12),
                 bargap = 0.3
                 )
        er_plot <- plot_ly(
          x = as.character(dx$epitopes),
          y = props/den,
          customdata = as.character(dx$epitopes),
          type = 'bar',
          marker = list(color = '#4C78A8')
        ) |>
          layout(title=list(text=paste0("Proportion of Mutations per Epitope<br>", gsub("(.{50})(?=.)", "\\1<br>", virus, perl = TRUE)),font = list(size = 12)),
                 margin = list(t = 100),
                 xaxis = list(title = "Epitope"),
                 yaxis = list(title = "Proportion per epitope"),
                 plot_bgcolor = '#ffffff',   # plot area white
                 paper_bgcolor = '#ffffff',  # outside plot white
                 font = list(size = 12),
                 bargap = 0.3
                 )
        
        ep_path <- tempfile(fileext = ".png")
        er_path <- tempfile(fileext = ".png")
        plotly::save_image(ep_plot, ep_path, width = 800, height = 500, scale = 2, format="png")
        plotly::save_image(er_plot, er_path, width = 800, height = 500, scale = 2, format="png")
        merged_plot_page <- magick::image_blank(width = 800, height = 1200, color = "white")
        epitope_plot_image <- magick::image_resize(magick::image_read(ep_path), "800x500")
        epitoperatio_plot_image <- magick::image_resize(magick::image_read(er_path), "800x500")
        merged_plot_page <- magick::image_composite(merged_plot_page, epitope_plot_image, gravity="northwest")
        merged_plot_page <- magick::image_composite(merged_plot_page, epitoperatio_plot_image, gravity="northwest",offset = "+0+600")
        all_pages <- c(all_pages, merged_plot_page)
      }
      
      magick::image_write(all_pages, path = file, format = "pdf")
    },
    contentType = "application/pdf"
  )
  
}

# Run the app ----
shinyApp(ui = ui, server = server)
