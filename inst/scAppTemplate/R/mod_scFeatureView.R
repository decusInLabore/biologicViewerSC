#' scFeatureView UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd 
#'
#' @importFrom shiny NS tagList 
mod_scFeatureView_ui <- function( 
    id , title, 
    xSel = NULL, 
    ySel = NULL, 
    colorSel = NULL
){
    ns <- NS( id )
    ## Load parameters ##
    startUpList <- golem::get_golem_options( which = "startUpList" )
    geneDefault <- startUpList$keyList$geneDefault
    dropDownList <- startUpList$utilityList$dropDownList
    numCols <- startUpList$utilityList$numCols
    nonNumCols <- startUpList$utilityList$nonNumCols
    splitOptions <- startUpList$utilityList$dropDownList$splitByColumn$selOptions
  
    ## Set defaults ##
    if (is.null(xSel)){
        xSel <- as.vector(dropDownList[["x_axis"]][["default"]])
    }
    
    if (is.null(ySel)){
      ySel <- as.vector(dropDownList[["y_axis"]][["default"]])
    }
    
    if (is.null(colorSel)){
      colorSel <- as.vector(dropDownList[["colorBy"]][["default"]])
    }
  
    ## Tab panel ##
    tabPanel(
        title = title, 
        # Sidebar panels
        sidebarPanel(
            ## Item sidepanel
            helpText(
                paste0(
                    "To create a Violin Plot plot, select, for example, as x-axis: seurat clusters, as y-axis: log10Expr and as colorBy: seurat clusters. \n\n To view averaged expression values for signature gene categories, start typing cat_ in the search box to see category suggestions. "
                )
            ),
          
            ## Item sidepanel
            conditionalPanel(
                condition = paste0(
                    'input[\'', ns('colorBy'), "\'] == \'lg10Expr\' || input[\'", ns('x_axis'), "\'] == \'lg10Expr\' || input[\'", ns('y_axis'), "\'] == \'lg10Expr\'  "
                ),
              
                selectizeInput(
                    ns("gene"), 
                    label = as.vector(dropDownList[["gene"]][["displayName"]]),
                    choices = NULL, 
                    options = list(maxOptions = 50))
            ),
            ## Item sidepanel
            selectInput(
                ns("x_axis"),
                label = as.vector(dropDownList[["x_axis"]][["displayName"]]),
                choices =dropDownList[["x_axis"]][["selOptions"]],
                selected = xSel
            ),
            ## Item sidepanel
            selectInput(
                ns("y_axis"),
                label = as.vector(dropDownList[["y_axis"]][["displayName"]]),
                choices =dropDownList[["y_axis"]][["selOptions"]],
                selected = ySel
            ),
            ## Item sidepanel
            selectInput(
                ns("splitByColumn"),
                label = as.vector(dropDownList[["splitByColumn"]][["displayName"]]),
                choices =dropDownList[["splitByColumn"]][["selOptions"]],
                selected = as.vector(dropDownList[["splitByColumn"]][["default"]])
            ),
            ## Item sidepanel
            selectInput(
                ns("colorBy"),
                label = as.vector(dropDownList[["colorBy"]][["displayName"]]),
                choices =dropDownList[["colorBy"]][["selOptions"]],
                selected = colorSel
            ),
            
            ## Item sidepanel
            conditionalPanel(
                condition = paste0(paste0('input[\'', ns('colorBy'), "\'] == \'",numCols,"\'"), collapse = " || "),
                colourpicker::colourInput(ns("dotcolor"), "Select High Color", "darkblue"),
                colourpicker::colourInput(ns("lowColor"), "Select Low color", "#D3D3D3")
            ),
            ## Item sidepanel
            conditionalPanel(
                condition = paste0(paste0('input[\'', ns('colorBy'), "\'] == \'",nonNumCols,"\'"), collapse = " || "),
                #condition = paste0("input.colorBy == '",nonNumCols,"'", collapse = "||"),
                uiOutput(ns("clusterColorPanelNew"))
            ),
            ## Item sidepanel
            selectInput(
                ns("background"),
                label = "Select Background",
                choices =c("Grey" = "grey", "White" = "white","Minimal" = "minimal", "Plain" =  "plain"),
                selected = "white"
            ),
            
            ## Item sidepanel
            sliderInput(
                ns("dotsize"), 
                "Choose a Dotsize",
                min = 0.01, 
                max = 2, 
                value = 1
            ),
            ## Item sidepanel
            checkboxInput(
                ns("showPlotLegend"), 
                "Show Plot Legends", 
                value = TRUE, 
                width = NULL
            ),
            br(),
            br(),
            ## Item sidepanel
            downloadButton(ns('plotDLall'), "Download Plot Images"),
            br(),
            br(),
            shiny::bookmarkButton(),
            br(),
            br(),
            
            ## Item sidepanel
            conditionalPanel(
                condition = paste0('input[\'', ns('colorBy'), "\'] != \'lg10Expr\'"),
                downloadButton(ns("downloadData"), "Download Color Selection")
            )
          ), # End sidepanel
          
          mainPanel(
              if (requireNamespace("shinycssloaders", quietly = TRUE)){
                  shinycssloaders::withSpinner(uiOutput(ns("plotsFV")), color = "#C4DEB9")
              } else {
                  uiOutput(ns("plotsFV"))
              }

          )
  )
}






#' scFeatureView Server Functions
#'
#' Reactive flow: the expression of the selected gene is queried once per
#' change of gene / axes / split / colour column (`rplotList`); the plot
#' objects (`rPlots`) are rebuilt when display options change; outputs are
#' registered once (plots again only when the number of panels changes).
#'
#' @param id Module id.
#' @noRd
mod_scFeatureView_server <- function(id){
    moduleServer( id, function(input, output, session){
        ns <- session$ns

        startUpList <- golem::get_golem_options(which = "startUpList")
        allGenes <- startUpList$utilityList$allGenes
        geneDefault <- startUpList$keyList$geneDefault
        numCols <- startUpList$utilityList$numCols

        ## gene list is sent server side (fast for large gene lists)
        updateSelectizeInput(session, "gene", choices = allGenes, selected = geneDefault, server = TRUE)

        ## colour pickers: ids from the colour column and the row number, so
        ## category values (spaces, "gene", ...) never clash with other inputs
        colorInputId <- function(colorBy, i) paste0("col_", gsub("[^A-Za-z0-9]", "_", colorBy), "_", i)

        rColorTable <- reactive({
            req(input$colorBy)
            createColorTable(startUpList = startUpList, colorBy = input$colorBy)
        })

        output$clusterColorPanelNew <- renderUI({
            req(input$colorBy)
            if (input$colorBy %in% numCols) return(NULL)
            dfColSel <- rColorTable()
            labelID <- names(dfColSel)[1]
            colorBy <- input$colorBy
            do.call(tagList, lapply(seq_len(nrow(dfColSel)), function(i) {
                colourpicker::colourInput(
                    inputId = ns(colorInputId(colorBy, i)),
                    label = paste0(as.vector(dfColSel[i, 1]), " ", labelID, " Color"),
                    value = as.vector(dfColSel[i, "dotColor"])
                )
            }))
        })

        ## colours in use (colour picker values override the defaults)
        rCols <- reactive({
            req(input$colorBy)
            if (input$colorBy %in% numCols) return(NULL)
            dfColourSel <- rColorTable()
            cols <- as.vector(dfColourSel$dotColor)
            for (i in seq_along(cols)) {
                v <- input[[colorInputId(input$colorBy, i)]]
                if (!is.null(v) && nzchar(v)) cols[i] <- v
            }
            names(cols) <- as.vector(dfColourSel[, input$colorBy])
            cols
        })

        ## data for the plots
        rplotList <- reactive({
            req(input$x_axis, input$y_axis, input$splitByColumn, input$colorBy)
            createDfTemp(
                startUpList = startUpList,
                gene = input$gene,
                splitByColumn = input$splitByColumn,
                colorBy = input$colorBy,
                x_axis = input$x_axis,
                y_axis = input$y_axis
            )
        })

        ## ggplot objects (used by the plot outputs and the PDF download)
        rPlots <- reactive({
            plotList <- rplotList()
            req(plotList[["plot_data"]])
            dimVec <- plotList[["dimVec"]]
            cols <- rCols()
            lapply(seq_along(plotList[["plot_data_names"]]), function(i) {
                featureViewPlot(
                    df = plotList[["plot_data"]][[i]],
                    plot_name = paste0(plotList[["plot_data_names"]][i]),
                    colorBy = input$colorBy,
                    dotsize = input$dotsize,
                    lowColor = input$lowColor,
                    dotcolor = input$dotcolor,
                    background = input$background,
                    x_axis = input$x_axis,
                    y_axis = input$y_axis,
                    maxX = dimVec[2],
                    minX = dimVec[1],
                    maxY = dimVec[4],
                    minY = dimVec[3],
                    geneSel = input$gene,
                    maxExpr = plotList[["maxExpr"]],
                    showPlotLegend = input$showPlotLegend,
                    colVec = cols
                )
            })
        })

        nPlots <- reactive(length(rplotList()[["plot_data_names"]]))

        output$plotsFV <- renderUI({
            do.call(tagList, lapply(seq_len(nPlots()), function(i) plotOutput(ns(paste0("plot", i)))))
        })

        observeEvent(nPlots(), {
            lapply(seq_len(nPlots()), function(i) {
                output[[paste0("plot", i)]] <- renderPlot({
                    p <- rPlots()
                    req(length(p) >= i)
                    p[[i]]
                })
            })
        })

        output$plotDLall <- downloadHandler(
            filename = function() paste0("FeatureViewPlot.", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf"),
            content = function(file) {
                grDevices::pdf(file)
                on.exit(grDevices::dev.off())
                for (p in rPlots()) print(p)
            }
        )

        ## current colours in the format of parameters/colorParameters.txt
        output$downloadData <- downloadHandler(
            filename = function() paste0("colorParameters.", input$colorBy, ".txt"),
            content = function(file) {
                cols <- rCols()
                if (is.null(cols)) cols <- character(0)
                df <- data.frame(menuName = rep(input$colorBy, length(cols)), colOption = names(cols),
                                 colOptionName = gsub("_", " ", names(cols)), colSel = unname(cols),
                                 displayOrder = seq_along(cols), stringsAsFactors = FALSE)
                utils::write.table(df, file, sep = "\t", row.names = FALSE)
            }
        )
    })
}

## To be copied in the UI
# mod_scFeatureView_ui("scFeatureView_1")

## To be copied in the server
# mod_scFeatureView_server("scFeatureView_1")
