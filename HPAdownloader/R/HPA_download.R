#' 启动HPA免疫组化图谱下载工具
#'
#' 一个基于Shiny的交互式工具，用于下载HPA（Human Protein Atlas）免疫组化图谱数据和图片
#' @export
#' @import shiny
#' @importFrom clusterProfiler bitr
#' @importFrom org.Hs.eg.db org.Hs.eg.db
#' @import HPAanalyze
#' @examples
#' \dontrun{
#' # 启动应用
#' runHPAapp()
#' }
runHPAapp <- function() {
  # 定义轻量版路径处理函数（仅清洗，不校验无效字符）
  clean_path <- function(path) {
    # 1. 移除路径两端的引号（单/双引号）
    path <- gsub('^["\']|["\']$', '', path)
    # 2. 将反斜杠\替换为正斜杠/（避免转义错误）
    path <- gsub("\\\\", "/", path)
    path <- gsub("\\", "/", path, fixed = TRUE)
    # 3. 标准化路径（移除末尾多余的/、连续的/）
    path <- gsub("/+", "/", path) # 把//替换为/
    path <- gsub("/$", "", path)  # 移除末尾/
    # 4. 移除首尾空格
    path <- trimws(path)
    return(path)
  }
  
  # 定义Shiny UI界面（100% 保留你的原始代码）
  ui <- fluidPage(
    # 页面标题
    titlePanel("HPA免疫组化图谱下载工具"),
    
    # 布局：侧边栏 + 主面板
    sidebarLayout(
      sidebarPanel(
        width = 3,
        # 第一步：输入Gene Symbol
        textInput("gene_symbol", "请输入Gene Symbol：", placeholder = "例如：TP53"),
        actionButton("convert_btn", "转换并查询HPA信息"),
        hr(), # 分隔线
        
        # 第二步：选择抗体（动态生成，初始隐藏）
        uiOutput("antibody_select_ui"),
        actionButton("show_antibody_btn", "查看选中抗体数据"),
        hr(),
        
        # 第三步：数据列选择（动态生成，初始隐藏）
        uiOutput("column_select_ui"),
        hr(),
        
        # 第四步：下载设置（简化提示）
        selectInput("download_type", "下载类型：", choices = c("single" = "single", "全部" = "all")),
        div(
          style = "color: #28a745; font-size: 12px; margin-bottom: 5px; padding: 8px; background-color: #f0fff4; border-radius: 3px;",
          "✅ 支持中文/Windows路径（示例：F:/BaiduSyncdisk/HE）"
        ),
        textInput("save_dir", "存储文件夹路径：", placeholder = "例如：F:/BaiduSyncdisk/HE 或 D:/HPA_data"),
        # 样本ID输入提示
        div(
          style = "color: #666; font-size: 12px; margin-bottom: 5px;",
          "📌 样本ID输入格式提示：需输入数据表格中patientId列的原始值（字母+数字组合）"
        ),
        div(
          style = "color: #999; font-size: 11px; margin-bottom: 8px;",
          "示例：PA2245、CAB007892、HPA001234（请参考右侧数据表格中的patientId列）"
        ),
        textInput("single_sample", "单个样本ID（仅single模式需填）：", placeholder = "例如：PA2245"),
        actionButton("download_btn", "开始下载")
      ),
      
      mainPanel(
        # 展示转换结果
        verbatimTextOutput("convert_result"),
        # 展示抗体信息
        verbatimTextOutput("antibody_info"),
        # 展示选中列的抗体数据（前10行）
        tableOutput("antibody_data"),
        # 样本ID提示
        uiOutput("sample_id_hint"),
        # 下载状态提示（展示清洗后的路径）
        verbatimTextOutput("download_status")
      )
    )
  )
  
  # 定义Shiny服务器逻辑（100% 保留你的原始代码）
  server <- function(input, output, session) {
    # 定义反应式变量存储关键数据
    rv <- reactiveValues(
      ens_id = NULL,    # 转换后的ENSEMBL ID
      xml = NULL,       # HPA的XML数据
      ab = NULL,        # 抗体信息
      hpa_data = NULL,  # 选中抗体的原始样本数据
      selected_cols = NULL # 用户选中的列名
    )
    
    # 第一步：点击按钮转换Gene Symbol并查询HPA信息
    observeEvent(input$convert_btn, {
      # 清空之前的结果
      rv$ens_id <- NULL
      rv$xml <- NULL
      rv$ab <- NULL
      rv$hpa_data <- NULL
      rv$selected_cols <- NULL
      
      # 获取输入的Gene Symbol
      gene <- trimws(input$gene_symbol)
      if (gene == "") {
        output$convert_result <- renderPrint({cat("错误：请输入有效的Gene Symbol！")})
        return()
      }
      
      # 基因ID转换
      tryCatch({
        ens_id <- bitr(geneID = gene, fromType = "SYMBOL", toType = "ENSEMBL", OrgDb = "org.Hs.eg.db")
        if (is.null(ens_id) || nrow(ens_id) == 0 || is.na(ens_id$ENSEMBL[1])) {
          output$convert_result <- renderPrint({cat(paste0("错误：", gene, " 无法转换为ENSEMBL ID！"))})
          return()
        }
        rv$ens_id <- ens_id
        
        # 展示转换结果
        output$convert_result <- renderPrint({
          cat(paste0("Gene Symbol: ", gene, "\n转换后的ENSEMBL ID: ", ens_id$ENSEMBL[1]))
        })
        
        # 查询HPA数据库信息
        cat(paste0("正在查询ENSEMBL为:", ens_id$ENSEMBL[1], "的HPA数据库信息...\n"))
        xml <- hpaXmlGet(ens_id$ENSEMBL[1])
        if (is.na(xml)) {
          output$antibody_info <- renderPrint({cat("错误：未查询到该ENSEMBL ID的HPA信息！")})
          return()
        }
        rv$xml <- xml
        
        # 提取抗体信息
        ab <- hpaXmlAntibody(xml)
        rv$ab <- ab
        if (length(ab$id) > 0) {
          ab_id_str <- paste(as.character(ab$id), collapse = ", ")
          output$antibody_info <- renderPrint({
            cat(paste0("已查询到HPA信息！\n检索到的抗体ID：", ab_id_str))
          })
          # 动态生成抗体选择下拉框
          output$antibody_select_ui <- renderUI({
            selectInput("antibody_id", "请选择要查看的抗体：", choices = ab$id)
          })
        } else {
          output$antibody_info <- renderPrint({cat("已查询到HPA信息，但未检索到任何抗体信息！")})
        }
      }, error = function(e) {
        output$convert_result <- renderPrint({cat(paste0("错误：", e$message))})
      })
    })
    
    # 第二步：点击按钮展示选中抗体的数据，并生成列选择多选框
    observeEvent(input$show_antibody_btn, {
      if (is.null(rv$xml) || is.null(rv$ab) || length(rv$ab$id) == 0) {
        output$antibody_data <- renderTable({NULL})
        output$antibody_data <- renderPrint({cat("请先完成第一步：转换Gene Symbol并查询到抗体信息！")})
        output$sample_id_hint <- renderUI({NULL})
        output$column_select_ui <- renderUI({NULL})
        return()
      }
      
      # 获取选中的抗体ID
      ab_id <- input$antibody_id
      if (is.null(ab_id)) {
        output$antibody_data <- renderPrint({cat("错误：请先选择一个抗体！")})
        output$sample_id_hint <- renderUI({NULL})
        output$column_select_ui <- renderUI({NULL})
        return()
      }
      
      # 提取该抗体的样本数据
      tryCatch({
        expr <- hpaXmlTissueExpr(rv$xml)
        names(expr) <- rv$ab$id
        hpa_data <- expr[[ab_id]]
        rv$hpa_data <- hpa_data
        
        # 生成列选择多选框（动态获取数据列名）
        all_cols <- colnames(hpa_data)
        # 核心列（下载必需，强制保留）
        core_cols <- c("patientId", "imageUrl", "tissueDescription1")
        # 可选列（用户可自由勾选）
        optional_cols <- setdiff(all_cols, core_cols)
        
        output$column_select_ui <- renderUI({
          tagList(
            div(style = "font-weight: bold; margin-bottom: 5px;", "选择要下载的列："),
            div(style = "color: #666; font-size: 12px; margin-bottom: 8px;", 
                "注：patientId/imageUrl/tissueDescription1为下载必需列，会强制保留，无需勾选"),
            checkboxGroupInput(
              "optional_cols", 
              "可选列（可自由勾选）：",
              choices = optional_cols,
              selected = optional_cols # 默认全选
            )
          )
        })
        
        # 初始展示所有列的前10行数据
        rv$selected_cols <- all_cols
        show_data <- hpa_data[1:min(10, nrow(hpa_data)), all_cols]
        output$antibody_data <- renderTable({show_data}, rownames = TRUE)
        
        # 样本ID提示
        output$sample_id_hint <- renderUI({
          div(
            style = "margin-top: 15px; padding: 8px; background-color: #f8f9fa; border-left: 3px solid #007bff; font-size: 13px;",
            HTML(paste0(
              "<strong>下载提示：</strong><br/>",
              "1. 如需下载单个样本，请复制上表中 <code>patientId</code> 列的数值；<br/>",
              "2. 本次数据中可下载的样本ID示例：", 
              paste(head(hpa_data$patientId, 3), collapse = "、"), "；<br/>",
              "3. 请确保输入的样本ID与表格中完全一致（区分大小写）。"
            ))
          )
        })
      }, error = function(e) {
        output$antibody_data <- renderPrint({cat(paste0("获取抗体数据失败：", e$message))})
        output$sample_id_hint <- renderUI({NULL})
        output$column_select_ui <- renderUI({NULL})
      })
    })
    
    # 监听列选择变化，实时更新展示的数据
    observe({
      if (is.null(rv$hpa_data)) return()
      
      core_cols <- c("patientId", "imageUrl", "tissueDescription1")
      optional_cols <- input$optional_cols %||% c()
      selected_cols <- c(core_cols, optional_cols)
      selected_cols <- intersect(selected_cols, colnames(rv$hpa_data))
      rv$selected_cols <- selected_cols
      
      if (length(selected_cols) > 0) {
        show_data <- rv$hpa_data[1:min(10, nrow(rv$hpa_data)), selected_cols]
        output$antibody_data <- renderTable({show_data}, rownames = TRUE)
      }
    })
    
    # 第三步：点击按钮下载选中列的样本数据
    observeEvent(input$download_btn, {
      # 检查必要数据
      if (is.null(rv$hpa_data) || is.null(rv$selected_cols)) {
        output$download_status <- renderPrint({cat("错误：请先查看抗体数据并选择要下载的列！")})
        return()
      }
      if (input$save_dir == "") {
        output$download_status <- renderPrint({cat("错误：请输入存储文件夹路径！")})
        return()
      }
      
      # 清洗路径（仅转义/去引号，不校验无效字符）
      raw_dir <- input$save_dir
      clean_dir <- clean_path(raw_dir)
      
      # 展示路径处理结果
      output$download_status <- renderPrint({
        cat(paste0("原始输入路径：", raw_dir, "\n处理后路径：", clean_dir, "\n"))
      })
      
      # 检查路径是否为空
      if (nchar(clean_dir) == 0) {
        output$download_status <- renderPrint({cat("错误：处理后的路径为空，请输入有效路径！")})
        return()
      }
      
      # 创建文件夹（忽略警告，仅捕获错误）
      tryCatch({
        if (!dir.exists(clean_dir)) {
          dir.create(clean_dir, recursive = TRUE, showWarnings = FALSE)
          if (!dir.exists(clean_dir)) {
            cat(paste0("错误：无法创建文件夹 ", clean_dir, "，请检查路径权限或是否为合法路径！\n"))
            return()
          }
          cat(paste0("文件夹不存在，已自动创建：", clean_dir, "\n"))
        }
      }, error = function(e) {
        cat(paste0("错误：创建文件夹失败 - ", e$message, "\n"))
        return()
      })
      
      # 筛选数据
      hpa_data_filtered <- rv$hpa_data[, rv$selected_cols, drop = FALSE]
      if (input$download_type == "single") {
        sample_id <- trimws(input$single_sample)
        if (sample_id == "" || !sample_id %in% hpa_data_filtered$patientId) {
          cat(paste0("错误：样本ID ", sample_id, " 不存在！\n可下载的样本ID示例：", 
                     paste(head(hpa_data_filtered$patientId, 3), collapse = "、"), "\n"))
          return()
        }
        download_data <- hpa_data_filtered[hpa_data_filtered$patientId == sample_id, , drop = FALSE]
      } else {
        download_data <- hpa_data_filtered
      }
      
      # 保存CSV
      csv_name <- paste0("HPA_", rv$ab$id[1], "_selected_data.csv")
      csv_path <- file.path(clean_dir, csv_name)
      tryCatch({
        write.csv(download_data, csv_path, row.names = FALSE, fileEncoding = "UTF-8")
        cat(paste0("已保存选中列的表格数据：", csv_path, "\n"))
      }, error = function(e) {
        cat(paste0("警告：保存CSV失败 - ", e$message, "\n"))
      })
      
      # 下载图片
      cat(paste0("开始下载 ", nrow(download_data), " 个样本图片...\n"))
      success_count <- 0
      fail_count <- 0
      fail_list <- c()
      
      for (i in 1:nrow(download_data)) {
        file_name <- paste(download_data$patientId[i], download_data$tissueDescription1[i], ".jpg", sep = "-")
        file_name <- gsub("[:*?\"<>|/\\]", "_", file_name) # 仅清洗文件名
        file_path <- file.path(clean_dir, file_name)
        
        tryCatch({
          download.file(download_data$imageUrl[i], file_path, mode = "wb", quiet = TRUE)
          success_count <- success_count + 1
        }, error = function(e) {
          fail_count <- fail_count + 1
          fail_list <- c(fail_list, download_data$patientId[i])
        })
      }
      
      # 输出结果
      cat(paste0("图片下载完成！\n成功：", success_count, " 个\n失败：", fail_count, " 个\n"))
      if (fail_count > 0) {
        cat(paste0("失败样本ID：", paste(fail_list, collapse = ", "), "\n"))
      }
      cat(paste0("文件最终保存路径：", clean_dir, "\n"))
      cat("✅ 下载完成：包含选中列的CSV表格 + 样本图片文件")
    })
  }
  
  # 运行Shiny应用（100% 保留你的原始代码）
  shinyApp(ui = ui, server = server)
}

# 兼容HPAanalyze包的别名设置（解决hpaXmlGet等函数调用问题）
if (!exists("hpaXmlGet")) {
  hpaXmlGet <- function(ensembl_id) {
    HPAanalyze::hpa_get_xml(ensembl_id)
  }
}

if (!exists("hpaXmlAntibody")) {
  hpaXmlAntibody <- function(xml_data) {
    ab <- HPAanalyze::hpa_extract(xml_data, type = "antibody")
    # 适配列名：antibody_id -> id（兼容原始代码）
    if ("antibody_id" %in% colnames(ab)) {
      ab$id <- ab$antibody_id
    }
    return(ab)
  }
}

if (!exists("hpaXmlTissueExpr")) {
  hpaXmlTissueExpr <- function(xml_data) {
    expr <- HPAanalyze::hpa_extract(xml_data, type = "tissue")
    # 适配列名：sample_id -> patientId、image_url -> imageUrl、tissue_description -> tissueDescription1
    if ("sample_id" %in% colnames(expr)) {
      expr$patientId <- expr$sample_id
    }
    if ("image_url" %in% colnames(expr)) {
      expr$imageUrl <- expr$image_url
    }
    if ("tissue_description" %in% colnames(expr)) {
      expr$tissueDescription1 <- expr$tissue_description
    }
    
    # 适配原始代码的列表结构（按antibody_id分组）
    expr_list <- split(expr, expr$antibody_id)
    return(expr_list)
  }
}

# 定义%||%运算符（兼容原始代码）
if (!exists("%||%")) {
  `%||%` <- function(x, y) {
    if (is.null(x)) y else x
  }
}