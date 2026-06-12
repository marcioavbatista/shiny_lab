library(shiny)
library(shinydashboard)
library(dplyr)
library(tidyr)
library(ggplot2)
library(plotly)
library(readr)
library(stringr)
library(readxl)
library(rmarkdown)
library(tinytex)


bacterias_excluir <- c(
  "Staphylococcus auricularis",
  "Staphylococcus pseudintermediussp",
  "Staphylococcus epidermidis",
  "Staphylococcus haemolyticus",
  "Staphylococcus caprae",
  "Staphylococcus hominis",
  "Staphylococcus hominis ssp hominis",
  "Staphylococcus sp (coagssp hominis",
  "Staphylococcus sps warneri",
  "Corynebacterium sp",
  "Enterococcus spp",
  "Micrococcus sp",
  "Staphylococcus sp (coagulose negativa)",
  "Staphylococcus cohnii ssp urealyticus",
  "Staphylococcus lugdunensis",
  "Cryptococcus sp",
  "Grupo Bacillus cereus",
  "Staphylococcus pseudintermedius"
)

ui <- dashboardPage(
  dashboardHeader(title = "Análise de Hemoculturas"),
  dashboardSidebar(
    sidebarMenu(
      menuItem("Dashboard", tabName = "dashboard", icon = icon("dashboard")),
      menuItem("Estatística", tabName = "stats", icon = icon("calculator"))
    ),
    selectInput(
      "ano_filtro",
      "Ano",
      choices = c("Ambos", "2015", "2025"),
      selected = "Ambos"
    ),
    selectInput(
      "sexo_filtro",
      "Sexo",
      choices = c("Todos", "M", "F"),
      selected = "Todos"
    ),
    uiOutput("idade_ui"),
    uiOutput("setor_ui"),
    sliderInput("top_n", "Top N Bactérias", min = 5, max = 50, value = 15)
  ),
  dashboardBody(
    tabItems(
      tabItem(
        tabName = "dashboard",
        fluidRow(
          valueBoxOutput("total_box", width = 6),
          valueBoxOutput("bact_box", width = 6)
        ),
        fluidRow(
          box(plotlyOutput("plot_contagem", height = 450), width = 12)
        ),
        fluidRow(
          box(plotlyOutput("plot_idade", height = 400), width = 6),
          box(plotlyOutput("plot_sexo", height = 400), width = 6)
        )
      ),
      tabItem(
        tabName = "stats",
        fluidRow(
          box(
            title = "Configuração da Análise Avançada",
            width = 4,
            selectInput(
              "var_teste",
              "Agrupar por:",
              choices = c("Sexo", "Idade_Grupo", "Ano", "Setor")
            ),
            br(),
            downloadButton(
              "download_report",
              "Exportar Relatório PDF",
              class = "btn-primary"
            )
          ),
          box(
            title = "Composição Microbiológica Relativa (% por Grupo)",
            width = 8,
            plotlyOutput("plot_stats_comp", height = 300)
          )
        ),
        fluidRow(
          box(
            title = "Relatório de Inferência Estatística e Interpretação de Resíduos",
            width = 12,
            uiOutput("teste_resultado_ui")
          )
        )
      )
    )
  )
)

server <- function(input, output, session) {
  categorizar_setor <- function(clinica) {
    clinica_trim <- str_trim(clinica)
    case_when(
      clinica_trim %in%
        c(
          "3SPA",
          "2HSG",
          "DIP",
          "HDLA",
          "THEP",
          "APER",
          "LMAR",
          "OFTA"
        ) ~ "AMBULATORIO",
      clinica_trim %in%
        c(
          "ONPD",
          "HPED",
          "PMC",
          "NEON",
          "6 L",
          "6L",
          "6 N",
          "6N"
        ) ~ "PEDIATRIA",
      clinica_trim %in%
        c(
          "REUM",
          "CARD",
          "HEM",
          "TCAR",
          "GER",
          "HEMA",
          "NEUR",
          "TREN",
          "4NCB",
          "DERM",
          "NEFR",
          "9L",
          "9 L"
        ) ~ "ENFERMARIA",
      TRUE ~ "Outros"
    )
  }

  categorizar_idade <- function(idade_anos) {
    case_when(
      idade_anos < 1 ~ "Menor 1 ano",
      idade_anos >= 1 & idade_anos < 12 ~ "1 a 11 anos",
      idade_anos >= 12 & idade_anos < 18 ~ "12 a 17 anos",
      idade_anos >= 18 & idade_anos < 60 ~ "18 a 59 anos",
      idade_anos >= 60 ~ "60+ anos",
      TRUE ~ "Desconhecido"
    )
  }

  categorizar_sexo <- function(sexo) {
    case_when(
      str_to_upper(str_trim(sexo)) %in% c("F", "FEMININO") ~ "F",
      str_to_upper(str_trim(sexo)) %in% c("M", "MASCULINO") ~ "M",
      TRUE ~ sexo
    )
  }

  dados_processados <- reactive({
    df_2015 <- read_excel("data/Hemoculturas 2015.xlsx", col_types = "text") %>%
      filter(!str_trim(Clinica) %in% c("5L", "5 L")) %>%
      mutate(
        ID_Exame = paste0("2015_", row_number()),
        Ano = "2015",
        Idade = as.numeric(Idade_anos),
        Idade_Grupo = categorizar_idade(Idade),
        Setor = categorizar_setor(Clinica),
        Sexo = categorizar_sexo(Sexo)
      ) %>%
      select(
        ID_Exame,
        Ano,
        Sexo,
        Idade,
        Idade_Grupo,
        Setor,
        Clinica,
        Origem,
        Bac1 = RESL1,
        Bac2 = RESL2,
        Bac3 = RESL3
      ) %>%
      pivot_longer(cols = starts_with("Bac"), values_to = "Bacteria") %>%
      filter(!is.na(Bacteria), str_to_lower(Bacteria) != "negativo") %>%
      mutate(Bacteria = str_trim(Bacteria)) %>%
      filter(!Bacteria %in% bacterias_excluir) %>%
      distinct(ID_Exame, Bacteria, .keep_all = TRUE) %>%
      select(-name)

    df_2025 <- read_excel("data/Hemoculturas 2025.xlsx", col_types = "text") %>%
      filter(!str_detect(str_to_lower(MAT), "refluido") | is.na(MAT)) %>%
      filter(!str_trim(Clinica) %in% c("5L", "5 L")) %>%
      mutate(
        ID_Exame = paste0("2025_", row_number()),
        Ano = "2025",
        Idade = as.numeric(`Idade dias`) / 365.25,
        Idade_Grupo = categorizar_idade(Idade),
        Setor = categorizar_setor(Clinica),
        Sexo = categorizar_sexo(Sexo)
      ) %>%
      select(
        ID_Exame,
        Ano,
        Sexo,
        Idade,
        Idade_Grupo,
        Setor,
        Clinica,
        Origem,
        Bac1 = `Isolado 1`,
        Bac2 = `Isolado 2`,
        Bac3 = `Isolado 3`
      ) %>%
      pivot_longer(cols = starts_with("Bac"), values_to = "Bacteria") %>%
      filter(!is.na(Bacteria)) %>%
      mutate(Bacteria = str_trim(Bacteria)) %>%
      filter(!Bacteria %in% bacterias_excluir) %>%
      distinct(ID_Exame, Bacteria, .keep_all = TRUE) %>%
      select(-name)

    bind_rows(df_2015, df_2025)
  })

  output$idade_ui <- renderUI({
    req(dados_processados())
    grupos <- na.omit(unique(dados_processados()$Idade_Grupo))
    selectInput(
      "idade_filtro",
      "Faixa Etária",
      choices = c("Todas", sort(grupos)),
      selected = "Todas"
    )
  })

  output$setor_ui <- renderUI({
    req(dados_processados())
    setores <- na.omit(unique(dados_processados()$Setor))
    selectInput(
      "setor_filtro",
      "Setor",
      choices = c("Todos", sort(setores)),
      selected = "Todos"
    )
  })

  dados_filtrados <- reactive({
    req(dados_processados())
    df <- dados_processados()
    if (input$ano_filtro != "Ambos") {
      df <- df %>% filter(Ano == input$ano_filtro)
    }
    if (input$sexo_filtro != "Todos") {
      df <- df %>% filter(Sexo == input$sexo_filtro)
    }
    if (!is.null(input$idade_filtro) && input$idade_filtro != "Todas") {
      df <- df %>% filter(Idade_Grupo == input$idade_filtro)
    }
    if (!is.null(input$setor_filtro) && input$setor_filtro != "Todos") {
      df <- df %>% filter(Setor == input$setor_filtro)
    }
    df
  })

  output$total_box <- renderValueBox({
    valueBox(
      nrow(dados_filtrados()),
      "Isolados Válidos",
      icon = icon("vial"),
      color = "blue"
    )
  })

  output$bact_box <- renderValueBox({
    valueBox(
      length(unique(dados_filtrados()$Bacteria)),
      "Espécies Diferentes",
      icon = icon("bug"),
      color = "purple"
    )
  })

  output$plot_contagem <- renderPlotly({
    df_plot <- dados_filtrados() %>%
      count(Bacteria, sort = TRUE) %>%
      slice_head(n = input$top_n)

    p <- ggplot(
      df_plot,
      aes(
        x = reorder(Bacteria, n),
        y = n,
        text = paste("Bactéria:", Bacteria, "<br>Contagem:", n)
      )
    ) +
      geom_col(fill = "steelblue") +
      coord_flip() +
      theme_minimal() +
      labs(
        x = "",
        y = "Contagem",
        title = paste("Top", input$top_n, "Bactérias")
      )

    ggplotly(p, tooltip = "text")
  })

  output$plot_idade <- renderPlotly({
    p <- ggplot(dados_filtrados(), aes(x = Idade)) +
      geom_histogram(fill = "darkorange", bins = 30, color = "white") +
      theme_minimal() +
      labs(x = "Idade (Anos)", y = "Frequência", title = "Histograma de Idades")

    ggplotly(p)
  })

  output$plot_sexo <- renderPlotly({
    df_sexo <- dados_filtrados() %>%
      filter(!is.na(Sexo)) %>%
      count(Sexo)

    p <- ggplot(df_sexo, aes(x = Sexo, y = n, fill = Sexo)) +
      geom_col() +
      theme_minimal() +
      labs(x = "Sexo", y = "Contagem", title = "Distribuição por Sexo") +
      theme(legend.position = "none")

    ggplotly(p)
  })

  output$plot_stats_comp <- renderPlotly({
    df <- dados_filtrados()
    var_grupo <- input$var_teste

    top_bacterias <- df %>%
      count(Bacteria, sort = TRUE) %>%
      slice_head(n = 10) %>%
      pull(Bacteria)

    df_plot <- df %>%
      filter(Bacteria %in% top_bacterias) %>%
      filter(!is.na(.data[[var_grupo]]))

    req(nrow(df_plot) > 0)

    p <- ggplot(df_plot, aes(x = .data[[var_grupo]], fill = Bacteria)) +
      geom_bar(position = "fill") +
      theme_minimal() +
      labs(
        x = var_grupo,
        y = "Proporção Relativa",
        title = "Composição Microbiológica Relativa"
      ) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))

    ggplotly(p)
  })

  output$teste_resultado_ui <- renderUI({
    df <- dados_filtrados()
    var_grupo <- input$var_teste

    top_bacterias <- df %>%
      count(Bacteria, sort = TRUE) %>%
      slice_head(n = 10) %>%
      pull(Bacteria)

    df_teste <- df %>%
      filter(Bacteria %in% top_bacterias) %>%
      filter(!is.na(.data[[var_grupo]]))

    if (nrow(df_teste) == 0) {
      return(HTML(
        "<div class='alert alert-warning'>Dados insuficientes para realizar a inferência estatística nesta seleção.</div>"
      ))
    }

    tabela <- table(df_teste$Bacteria, df_teste[[var_grupo]])
    teste <- suppressWarnings(chisq.test(tabela, simulate.p.value = TRUE))

    p_val <- teste$p.value
    residuos <- teste$residuals

    significativo <- p_val < 0.05
    texto_conclusao <- if (significativo) {
      paste0(
        "<b>Conclusão Clínica:</b> O teste Qui-Quadrado de associação foi <b>significativo (p-valor = ",
        round(p_val, 4),
        ")</b>. Isso demonstra de forma inequívoca que a distribuição dos patógenos na corrente sanguínea difere de maneira expressiva entre as categorias da variável de agrupamento <b>",
        var_grupo,
        "</b>, indicando dependência epidemiológica estrutural."
      )
    } else {
      paste0(
        "<b>Conclusão Clínica:</b> O teste Qui-Quadrado de associação <b>não demonstrou relevância estatística (p-valor = ",
        round(p_val, 4),
        ")</b>. As variações percentuais observadas entre as categorias de <b>",
        var_grupo,
        "</b> podem ser justificadas pelo acaso, apontando para um perfil de distribuição patogênica homogêneo."
      )
    }

    desvios_significativos <- list()
    for (i in 1:nrow(residuos)) {
      for (j in 1:ncol(residuos)) {
        val <- residuos[i, j]
        if (abs(val) >= 1.96) {
          direcao <- if (val > 0) {
            "<b>MAIOR (excesso epidemiológico)</b>"
          } else {
            "<b>MENOR (escassez/sub-representação)</b>"
          }
          desvios_significativos <- c(
            desvios_significativos,
            paste0(
              "<li>A espécie <i>",
              rownames(residuos)[i],
              "</i> exibe frequência observada significativamente ",
              direcao,
              " no grupo indexado como <b>",
              colnames(residuos)[j],
              "</b> (Resíduo Padronizado: ",
              round(val, 2),
              ").</li>"
            )
          )
        }
      }
    }

    texto_residuos <- if (length(desvios_significativos) > 0) {
      paste0("<ul>", paste(desvios_significativos, collapse = ""), "</ul>")
    } else {
      "<p>Nenhum desvio crítico isolado foi detectado por meio dos resíduos padronizados (todas as células mantiveram-se dentro da oscilação natural esperada entre -1.96 e 1.96).</p>"
    }

    fluidRow(
      column(
        12,
        HTML(paste0(
          "<h4><b>Parâmetros Ativos do Espaço Amostral Corrente</b></h4>",
          "<p><b>Ano de Coleta Considerado:</b> ",
          input$ano_filtro,
          " | <b>Filtro de Sexo:</b> ",
          input$sexo_filtro,
          " | <b>Faixa Etária Selecionada:</b> ",
          if (is.null(input$idade_filtro)) "Todas" else input$idade_filtro,
          " | <b>Setor Hospitalar Ativo:</b> ",
          if (is.null(input$setor_filtro)) "Todos" else input$setor_filtro,
          "</p>",
          "<hr>",
          "<h4><b>Resultado Geral da Hipótese de Independência</b></h4>",
          "<p>",
          texto_conclusao,
          "</p>",
          "<hr>",
          "<h4><b>Interpretação Prática de Desvios Locais (Análise de Resíduos)</b></h4>",
          "<p>A avaliação dos resíduos padronizados mapeia as associações locais específicas responsáveis por direcionar o comportamento geral do teste:</p>",
          texto_residuos
        ))
      )
    )
  })

  output$download_report <- downloadHandler(
    filename = function() {
      paste0("Relatorio_Estatistico_", format(Sys.Date(), "%d_%m_%Y"), ".pdf")
    },
    content = function(file) {
      id_msg <- showNotification(
        "Gerando relatório PDF... Aguarde um momento.",
        duration = NULL,
        type = "message"
      )
      on.exit(removeNotification(id_msg), add = TRUE)

      id_unico <- paste0(
        "report_temp_",
        format(Sys.time(), "%Y%m%d%H%M%S"),
        "_",
        sample(1000:9999, 1)
      )
      rmd_temp <- paste0(id_unico, ".Rmd")
      pdf_temp <- paste0(id_unico, ".pdf")

      # MUDANÇA AQUI: Agora ele procura o arquivo .Rmd
      file.copy("report.Rmd", rmd_temp, overwrite = TRUE)

      params_list <- list(
        ano = input$ano_filtro,
        sexo = input$sexo_filtro,
        idade = if (is.null(input$idade_filtro)) {
          "Todas"
        } else {
          input$idade_filtro
        },
        setor = if (is.null(input$setor_filtro)) {
          "Todos"
        } else {
          input$setor_filtro
        },
        var_teste = input$var_teste
      )

      tryCatch(
        {
          # MUDANÇA AQUI: Usa o render do R Markdown nativo do shinyapps.io
          rmarkdown::render(
            input = rmd_temp,
            output_format = "pdf_document",
            output_file = pdf_temp,
            params = params_list,
            envir = new.env(parent = globalenv())
          )

          file.copy(pdf_temp, file, overwrite = TRUE)
        },
        error = function(e) {
          showNotification(
            paste("Erro na compilação do relatório:", e$message),
            type = "error",
            duration = 10
          )
        },
        finally = {
          if (file.exists(rmd_temp)) {
            file.remove(rmd_temp)
          }
          if (file.exists(pdf_temp)) file.remove(pdf_temp)
        }
      )
    }
  )
}

shinyApp(ui, server)
