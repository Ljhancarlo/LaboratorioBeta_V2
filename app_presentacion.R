if (.Platform$OS.type == "windows" && !grepl("utf-8|utf8", Sys.getlocale("LC_CTYPE"), ignore.case = TRUE)) {
  suppressWarnings(try(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), silent = TRUE))
}
paquetes <- c("shiny", "bslib", "ggplot2")
faltantes <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltantes) > 0) {
  stop(paste0("Faltan paquetes: ", paste(faltantes, collapse = ", "),
              ". Instálelos con install.packages(c(",
              paste(sprintf('"%s"', faltantes), collapse = ", "), "))"), call. = FALSE)
}
suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(ggplot2)
})



if (requireNamespace("sass", quietly = TRUE)) {
  options(sass.cache = file.path(tempdir(), "beta_estudio_sass_cache"))
}


fmt_num <- function(x, digits = 6) {
  if (length(x) != 1L || is.na(x)) return("No disponible")
  if (is.infinite(x)) return(if (x > 0) "+Inf" else "-Inf")
  formatC(x, format = "g", digits = digits, flag = "#")
}


validar_formas <- function(alpha, beta_shape) {
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 ||
      length(beta_shape) != 1L || !is.finite(beta_shape) || beta_shape <= 0) {
    stop("Los parámetros alfa y beta deben ser números finitos mayores que cero.", call. = FALSE)
  }
  invisible(TRUE)
}


partes_formas <- function(alpha, beta_shape) {
  escala <- max(alpha, beta_shape)
  suma_escalada <- alpha / escala + beta_shape / escala
  p <- (alpha / escala) / suma_escalada
  q <- (beta_shape / escala) / suma_escalada
  log_suma <- log(escala) + log(suma_escalada)
  log_suma_mas <- function(constante) {
    log_c <- log(constante)
    if (log_suma > log_c) {
      log_suma + log1p(constante * exp(-log_suma))
    } else {
      log_c + log1p(exp(log_suma) / constante)
    }
  }
  list(p = p, q = q, log_suma = log_suma,
       log_suma_1 = log_suma_mas(1),
       log_suma_2 = log_suma_mas(2),
       log_suma_3 = log_suma_mas(3))
}


exp_diff_log <- function(log_mayor, log_menor) {
  if (is.infinite(log_mayor) && log_mayor < 0) return(0)
  if (is.infinite(log_menor) && log_menor < 0) return(exp(log_mayor))
  diferencia <- min(0, log_menor - log_mayor)
  exp(log_mayor + log(-expm1(diferencia)))
}


beta_intervalo <- function(inferior, superior, alpha, beta_shape) {
  validar_formas(alpha, beta_shape)
  if (length(inferior) != 1L || length(superior) != 1L ||
      !is.finite(inferior) || !is.finite(superior) ||
      inferior < 0 || superior > 1 || inferior > superior) {
    stop("El intervalo debe cumplir 0 <= límite inferior <= límite superior <= 1.", call. = FALSE)
  }
  if (inferior == superior) return(0)
  if (inferior == 0) return(stats::pbeta(superior, alpha, beta_shape))
  if (superior == 1) return(stats::pbeta(inferior, alpha, beta_shape, lower.tail = FALSE))

  
  punto_medio <- inferior + (superior - inferior) / 2
  if (stats::pbeta(punto_medio, alpha, beta_shape) <= 0.5) {
    valor <- exp_diff_log(
      stats::pbeta(superior, alpha, beta_shape, log.p = TRUE),
      stats::pbeta(inferior, alpha, beta_shape, log.p = TRUE)
    )
  } else {
    valor <- exp_diff_log(
      stats::pbeta(inferior, alpha, beta_shape, lower.tail = FALSE, log.p = TRUE),
      stats::pbeta(superior, alpha, beta_shape, lower.tail = FALSE, log.p = TRUE)
    )
  }
  min(1, max(0, valor))
}




beta_resumen <- function(alpha, beta_shape) {
  validar_formas(alpha, beta_shape)
  partes <- partes_formas(alpha, beta_shape)
  p <- partes$p
  q <- partes$q

  
  media <- p
  
  varianza <- exp(log(p) + log(q) - partes$log_suma_1)
  desviacion <- sqrt(varianza)

  
  delta <- q - p
  if (delta == 0) {
    asimetria <- 0
  } else if (p == 0 || q == 0) {
    asimetria <- sign(delta) * Inf
  } else {
    log_abs_skew <- log(2) + log(abs(delta)) + 0.5 * partes$log_suma_1 -
      partes$log_suma_2 - 0.5 * (log(p) + log(q))
    asimetria <- sign(delta) * exp(log_abs_skew)
  }

  
  inversa_suma <- exp(-partes$log_suma)
  exceso_curtosis <- 6 * inversa_suma *
    ((p - q)^2 * (1 + inversa_suma) - p * q * (1 + 2 * inversa_suma)) /
    (p * q * (1 + 2 * inversa_suma) * (1 + 3 * inversa_suma))

  
  if (alpha > 1 && beta_shape > 1) {
    moda <- (p - inversa_suma) / (1 - 2 * inversa_suma)
    moda_texto <- paste0("Interior: ", fmt_num(moda, 7))
  } else if (alpha == 1 && beta_shape == 1) {
    moda <- NA_real_
    moda_texto <- "Todos los puntos entre 0 y 1 (uniforme)"
  } else {
    moda <- NA_real_
    extremos <- c(if (alpha < 1) "0" else NULL, if (beta_shape < 1) "1" else NULL)
    if (length(extremos) == 2) {
      moda_texto <- "La densidad diverge en ambos extremos (0 y 1)"
    } else if (length(extremos) == 1) {
      moda_texto <- paste0("La densidad diverge cerca de ", extremos)
    } else if (alpha == 1) {
      moda_texto <- "En el límite x = 0"
    } else if (beta_shape == 1) {
      moda_texto <- "En el límite x = 1"
    } else {
      moda_texto <- "No hay moda interior"
    }
  }

  forma <- if (alpha == 1 && beta_shape == 1) {
    "Uniforme en [0, 1]."
  } else if (alpha < 1 && beta_shape < 1) {
    "Forma de U; la densidad crece sin límite cerca de los dos extremos."
  } else if (alpha > 1 && beta_shape > 1) {
    "Unimodal en el interior del intervalo."
  } else if (alpha < 1 && beta_shape >= 1) {
    "Concentración hacia 0; puede divergir en ese extremo."
  } else if (alpha >= 1 && beta_shape < 1) {
    "Concentración hacia 1; puede divergir en ese extremo."
  } else {
    "Monótona o con extremo singular; revisar la densidad en 0 y 1."
  }

  list(media = media, varianza = varianza, desviacion = desviacion,
       asimetria = asimetria, exceso_curtosis = exceso_curtosis,
       moda = moda, moda_texto = moda_texto, forma = forma,
       log_beta = lbeta(alpha, beta_shape))
}




beta_curva <- function(alpha, beta_shape, inferior = 0, superior = 1, n = 1000) {
  
  probs <- seq(1e-7, 1 - 1e-7, length.out = n)
  x_cuantiles <- suppressWarnings(stats::qbeta(probs, alpha, beta_shape))
  x_regular <- seq(1e-7, 1 - 1e-7, length.out = max(300, floor(n / 2)))
  eps <- .Machine$double.eps^0.5
  x_limites <- c(
    if (inferior <= 0) suppressWarnings(stats::qbeta(1e-7, alpha, beta_shape)) else inferior,
    if (superior >= 1) suppressWarnings(stats::qbeta(1 - 1e-7, alpha, beta_shape)) else superior
  )
  x <- sort(unique(c(x_regular, x_cuantiles, x_limites)))
  x <- x[is.finite(x) & x > 0 & x < 1]
  x <- sort(unique(pmin(1 - eps, pmax(eps, x))))
  log_y <- stats::dbeta(x, alpha, beta_shape, log = TRUE)
  y <- exp(pmin(log_y, log(.Machine$double.xmax)))
  y[!is.finite(y)] <- .Machine$double.xmax

  
  positivos <- y[is.finite(y) & y > 0]
  techo <- if (length(positivos)) as.numeric(stats::quantile(positivos, 0.995, names = FALSE)) else 1
  recortado <- length(positivos) > 0 && max(positivos) > max(techo * 20, 1e6)
  if (recortado) y <- pmin(y, max(techo * 10, 1))
  data.frame(x = x, y = y, recortado = recortado)
}

crear_grafico_beta <- function(alpha, beta_shape, inferior, superior, resumen) {
  curva <- beta_curva(alpha, beta_shape, inferior, superior)
  region <- curva[curva$x >= inferior & curva$x <= superior, , drop = FALSE]
  nota <- if (isTRUE(curva$recortado[1])) {
    "Picos recortados solo para facilitar la lectura; probabilidades exactas."
  } else if (alpha < 1 || beta_shape < 1) {
    "La densidad puede divergir en 0 o 1; la curva se dibuja en el interior del soporte."
  } else {
    "Área sombreada: probabilidad del intervalo seleccionado."
  }
  g <- ggplot(curva, aes(x = x, y = y))
  if (nrow(region) >= 2) {
    g <- g + geom_ribbon(data = region, aes(ymin = 0, ymax = y),
                         fill = "#e06c4e", alpha = 0.32, inherit.aes = TRUE)
  }
  g <- g + geom_line(color = "#176b87", linewidth = 1.1) +
    geom_vline(xintercept = resumen$media, color = "#2d8a67", linetype = "dashed", linewidth = 0.8) +
    labs(title = paste0("Densidad Beta(", fmt_num(alpha, 5), ", ", fmt_num(beta_shape, 5), ")"),
         subtitle = paste0("Media = ", fmt_num(resumen$media, 5), "   |   Intervalo: [",
                           fmt_num(inferior, 5), ", ", fmt_num(superior, 5), "]"),
         x = "x (soporte: 0 a 1)", y = "Densidad f(x)", caption = nota) +
    coord_cartesian(xlim = c(0, 1), expand = FALSE) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", color = "#17324d"),
          panel.grid.minor = element_blank(),
          plot.caption = element_text(color = "#596579", hjust = 0))
  if (is.finite(resumen$moda)) {
    g <- g + geom_vline(xintercept = resumen$moda, color = "#9a64a5", linetype = "dotted", linewidth = 0.8)
  }
  g
}


datos_curvas_comparacion <- function(escenarios, n = 700) {
  probabilidades <- seq(1e-7, 1 - 1e-7, length.out = n)
  rejilla <- seq(1e-7, 1 - 1e-7, length.out = 500)
  curvas <- lapply(seq_len(nrow(escenarios)), function(i) {
    a <- escenarios$alpha[i]; b <- escenarios$beta[i]
    cuantiles <- suppressWarnings(stats::qbeta(probabilidades, a, b))
    x <- sort(unique(c(rejilla, cuantiles)))
    x <- x[is.finite(x) & x > 0 & x < 1]
    log_y <- stats::dbeta(x, a, b, log = TRUE)
    y <- exp(pmin(log_y, log(.Machine$double.xmax)))
    data.frame(x = x, densidad = y, escenario = escenarios$escenario[i])
  })
  datos <- do.call(rbind, curvas)
  positivos <- datos$densidad[is.finite(datos$densidad) & datos$densidad > 0]
  techo <- if (length(positivos)) as.numeric(stats::quantile(positivos, 0.995, names = FALSE)) else 1
  recortado <- length(positivos) > 0 && max(positivos) > max(techo * 25, 1e6)
  if (recortado) datos$densidad <- pmin(datos$densidad, max(techo * 10, 1))
  attr(datos, "recortado") <- recortado
  datos
}


crear_grafico_comparacion <- function(escenarios) {
  datos <- datos_curvas_comparacion(escenarios)
  medias <- data.frame(escenario = escenarios$escenario)
  medias$media <- mapply(function(a, b) beta_resumen(a, b)$media,
                         escenarios$alpha, escenarios$beta)
  recortado <- isTRUE(attr(datos, "recortado"))
  ggplot(datos, aes(x = x, y = densidad, color = escenario)) +
    geom_line(linewidth = 1.15) +
    geom_vline(data = medias, aes(xintercept = media, color = escenario),
               linetype = "dashed", linewidth = 0.65, show.legend = FALSE, inherit.aes = FALSE) +
    scale_color_manual(values = c("#147D8B", "#C17A32", "#4C6FBA")) +
    coord_cartesian(xlim = c(0, 1), expand = FALSE) +
    labs(title = "Cómo cambian las curvas Beta",
         subtitle = "Líneas discontinuas: esperanza de cada escenario",
         x = "x (entre 0 y 1)", y = "Densidad f(x)", color = "Escenario",
         caption = if (recortado) "Picos recortados por igual escala visual; las medidas de la tabla no se recortan." else NULL) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", color = "#17324D"),
          panel.grid.minor = element_blank(), legend.position = "bottom")
}



ajustar_beta_mle <- function(x) {
  if (length(x) < 3) stop("Se necesitan al menos 3 observaciones válidas para ajustar una Beta.", call. = FALSE)
  if (length(unique(x)) < 2) stop("Todas las observaciones son iguales; no existe un ajuste Beta finito estable.", call. = FALSE)
  media <- mean(x); v <- stats::var(x)
  k <- media * (1 - media) / v - 1
  inicio <- if (is.finite(k) && k > 0) c(log(media * k), log((1 - media) * k)) else c(0, 0)
  limite_inf <- log(1e-8); limite_sup <- log(1e8)
  objetivo <- function(log_formas) {
    a <- exp(log_formas[1]); b <- exp(log_formas[2])
    ll <- sum((a - 1) * log(x) + (b - 1) * log1p(-x) - lbeta(a, b))
    if (!is.finite(ll)) return(.Machine$double.xmax / 100)
    -ll
  }
  
  gradiente <- function(log_formas) {
    a <- exp(log_formas[1]); b <- exp(log_formas[2])
    digamma_suma <- digamma(a + b)
    c(
      -a * (sum(log(x)) - length(x) * (digamma(a) - digamma_suma)),
      -b * (sum(log1p(-x)) - length(x) * (digamma(b) - digamma_suma))
    )
  }
  ajuste <- stats::optim(
    pmin(limite_sup - 1e-6, pmax(limite_inf + 1e-6, inicio)), objetivo, gr = gradiente,
    method = "L-BFGS-B", lower = c(limite_inf, limite_inf),
    upper = c(limite_sup, limite_sup), control = list(maxit = 1500)
  )
  formas <- exp(ajuste$par)
  
  
  intervalos <- tryCatch({
    a <- formas[1]; b <- formas[2]; n <- length(x)
    trig_suma <- trigamma(a + b)
    informacion <- n * matrix(
      c(trigamma(a) - trig_suma, -trig_suma,
        -trig_suma, trigamma(b) - trig_suma),
      nrow = 2, byrow = TRUE
    )
    covarianza <- solve(informacion)
    var_log <- diag(covarianza) / formas^2
    if (any(!is.finite(var_log)) || any(var_log < 0)) stop("Información no positiva", call. = FALSE)
    se_log <- sqrt(var_log)
    z <- stats::qnorm(0.975)
    list(
      alpha = exp(log(a) + c(-1, 1) * z * se_log[1]),
      beta = exp(log(b) + c(-1, 1) * z * se_log[2])
    )
  }, error = function(e) list(alpha = c(NA_real_, NA_real_), beta = c(NA_real_, NA_real_)))
  list(alpha = formas[1], beta = formas[2], logLik = -ajuste$value,
       ci_alpha = intervalos$alpha, ci_beta = intervalos$beta,
       convergence = ajuste$convergence,
       en_limite = any(abs(ajuste$par - c(limite_inf, limite_inf)) < 1e-4) ||
         any(abs(ajuste$par - c(limite_sup, limite_sup)) < 1e-4))
}




parsear_datos_manual <- function(texto) {
  if (is.null(texto) || length(texto) != 1L || is.na(texto) || !nzchar(trimws(texto))) {
    return(numeric())
  }
  texto <- trimws(texto)
  partes_coma <- strsplit(texto, ",", fixed = TRUE)[[1]]
  solo_comas <- !grepl("[;[:space:]]", texto) && grepl(",", texto, fixed = TRUE)
  es_lista_coma <- solo_comas && (grepl("\\.", texto) || length(partes_coma) > 2L)

  
  if (es_lista_coma) {
    tokens <- trimws(partes_coma)
  } else {
    tokens <- trimws(unlist(strsplit(texto, "[;[:space:]]+", perl = TRUE), use.names = FALSE))
    
    tokens <- gsub("^,+|,+$", "", tokens)
  }
  tokens <- tokens[nzchar(tokens)]
  if (!length(tokens)) return(numeric())

  for (i in seq_along(tokens)) {
    if (grepl(",", tokens[i], fixed = TRUE)) {
      if (grepl("\\.", tokens[i])) {
        stop("No mezcle coma decimal y punto decimal en un mismo dato.", call. = FALSE)
      }
      if (length(strsplit(tokens[i], ",", fixed = TRUE)[[1]]) > 2L) {
        stop("Hay una coma ambigua. Use punto decimal o punto y coma entre datos.", call. = FALSE)
      }
      tokens[i] <- sub(",", ".", tokens[i], fixed = TRUE)
    }
  }
  valores <- suppressWarnings(as.numeric(tokens))
  invalido <- which(is.na(valores) | !is.finite(valores))
  if (length(invalido)) {
    stop(paste0("No pude leer el dato '", tokens[invalido[1]],
                "'. Use números separados por coma, punto y coma, espacios o saltos de línea."), call. = FALSE)
  }
  valores
}


tarjeta_formula <- function(titulo, ecuacion, detalle = NULL, codigo_r = NULL) {
  div(class = "formula-card",
      h4(titulo),
      div(class = "formula-equation", ecuacion),
      if (!is.null(detalle)) p(class = "formula-note", detalle),
      if (!is.null(codigo_r)) div(class = "formula-r", tags$span("R"), tags$code(codigo_r)))
}




server <- function(input, output, session) {
  
  
  adaptar_grafico <- function(g, id) {
    ancho <- session$clientData[[paste0("output_", id, "_width")]]
    if (length(ancho) != 1L || !is.finite(ancho) || ancho >= 600) return(g)
    pequeno <- ancho < 400
    envolver <- function(x, n) {
      if (is.null(x) || !is.character(x) || !length(x)) return(x)
      paste(strwrap(x, width = n), collapse = "\n")
    }
    g$labels$title <- envolver(g$labels$title, if (pequeno) 28 else 42)
    g$labels$subtitle <- envolver(g$labels$subtitle, if (pequeno) 34 else 50)
    g$labels$caption <- envolver(g$labels$caption, if (pequeno) 42 else 65)
    g + theme(
      text = element_text(size = if (pequeno) 9 else 10),
      plot.title = element_text(size = if (pequeno) 11 else 12, lineheight = 1.1, margin = margin(b = 5)),
      plot.subtitle = element_text(size = if (pequeno) 8 else 9, lineheight = 1.15, margin = margin(b = 7)),
      plot.caption = element_text(size = if (pequeno) 7 else 8, lineheight = 1.15, hjust = 0),
      axis.title = element_text(size = if (pequeno) 9 else 10),
      axis.text = element_text(size = if (pequeno) 8 else 9),
      legend.position = "bottom", legend.text = element_text(size = 8),
      legend.key.width = grid::unit(0.7, "cm"),
      plot.margin = margin(12, 12, 12, 12)
    )
  }
  escenario_guardado <- reactiveVal(NULL)

  observeEvent(input$forma_equilibrada, {
    updateSliderInput(session, "explorar_alpha", value = 4)
    updateSliderInput(session, "explorar_beta", value = 4)
  })
  observeEvent(input$forma_izquierda, {
    updateSliderInput(session, "explorar_alpha", value = 2)
    updateSliderInput(session, "explorar_beta", value = 7)
  })
  observeEvent(input$forma_derecha, {
    updateSliderInput(session, "explorar_alpha", value = 7)
    updateSliderInput(session, "explorar_beta", value = 2)
  })
  observeEvent(input$forma_extremos, {
    updateSliderInput(session, "explorar_alpha", value = 0.6)
    updateSliderInput(session, "explorar_beta", value = 0.6)
  })
  observeEvent(input$guardar_escenario, {
    escenario_guardado(c(alpha = input$explorar_alpha, beta = input$explorar_beta))
  })
  observeEvent(input$borrar_escenario, escenario_guardado(NULL))

  objetivos_juego <- data.frame(
    a = c(2, 5, 2.5, 7, 3, 1.5),
    b = c(5, 2, 2.5, 3, 7, 1.5)
  )
  objetivo_juego <- reactiveVal(1L)
  observeEvent(input$juego_nuevo, {
    anterior <- objetivo_juego()
    objetivo_juego(sample(setdiff(seq_len(nrow(objetivos_juego)), anterior), 1))
    updateSliderInput(session, "juego_a", value = 4)
    updateSliderInput(session, "juego_b", value = 4)
  })
  objetivo_actual <- reactive(objetivos_juego[objetivo_juego(), , drop = FALSE])
  puntaje_juego <- reactive({
    req(input$juego_a, input$juego_b)
    o <- objetivo_actual()
    x <- seq(.005, .995, length.out = 300)
    diferencia <- mean(abs(stats::dbeta(x, input$juego_a, input$juego_b) -
                           stats::dbeta(x, o$a, o$b)))
    round(100 * exp(-1.8 * diferencia))
  })
  output$juego_grafico <- renderPlot({
    esperar_dimensiones_plot("juego_grafico")
    req(input$juego_a, input$juego_b)
    o <- objetivo_actual()
    x <- seq(.005, .995, length.out = 500)
    curvas <- rbind(
      data.frame(x = x, y = stats::dbeta(x, o$a, o$b), curva = "Objetivo"),
      data.frame(x = x, y = stats::dbeta(x, input$juego_a, input$juego_b), curva = "Tu curva")
    )
    g <- ggplot(curvas, aes(x, y, color = curva, linetype = curva)) +
      geom_line(linewidth = 1.2) +
      scale_color_manual(values = c("Objetivo" = "#8B5BB3", "Tu curva" = "#168A8B")) +
      scale_linetype_manual(values = c("Objetivo" = "longdash", "Tu curva" = "solid")) +
      coord_cartesian(xlim = c(0, 1), expand = FALSE) +
      labs(title = "Iguala la curva objetivo", x = "Valor entre 0 y 1", y = "Densidad",
           color = NULL, linetype = NULL) +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold", color = "#17324D"),
            panel.grid.minor = element_blank(), legend.position = "bottom")
    adaptar_grafico(g, "juego_grafico")
  }, res = 110)
  output$juego_resultado <- renderUI({
    req(input$juego_a, input$juego_b)
    puntos <- puntaje_juego()
    o <- objetivo_actual()
    actual <- input$juego_a / (input$juego_a + input$juego_b)
    deseado <- o$a / (o$a + o$b)
    pista <- if (abs(actual - deseado) > .035) {
      if (actual < deseado) "La curva objetivo esta mas a la derecha: sube a o baja b." else
        "La curva objetivo esta mas a la izquierda: baja a o sube b."
    } else if (puntos < 95) {
      "El centro ya se parece. Ajusta ambos controles para igualar la altura y dispersion."
    } else "Excelente: las dos curvas casi coinciden."
    tagList(div(class = "game-score", paste0(puntos, " / 100")),
            p(class = "game-hint", pista),
            if (puntos >= 95) p(class = "reto-exito", "Reto superado. Prueba una curva nueva."))
  })
  output$explorar_grafico <- renderPlot({
    esperar_dimensiones_plot("explorar_grafico")
    a <- input$explorar_alpha; b <- input$explorar_beta
    u <- input$explorar_umbral
    req(is.finite(a), is.finite(b), a > 0, b > 0, is.finite(u))
    curva <- beta_curva(a, b)
    curva$densidad <- pmin(curva$y, max(8, stats::quantile(curva$y, .98, na.rm = TRUE) * 2))
    area <- curva[curva$x <= u, , drop = FALSE]
    g <- ggplot(curva, aes(x, densidad)) +
      geom_area(data = area, fill = "#59C5B0", alpha = .32) +
      geom_line(color = "#137F8B", linewidth = 1.25) +
      geom_vline(xintercept = u, color = "#D28440", linetype = "dashed", linewidth = .8) +
      coord_cartesian(xlim = c(0, 1), expand = FALSE) +
      labs(title = "Explorador de formas", subtitle = paste0("Curva actual: a = ", a, "   b = ", b),
           x = "Proporcion entre 0 y 1", y = "Densidad",
           caption = "Area verde: probabilidad acumulada hasta el limite naranja.") +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold", color = "#17324D"), panel.grid.minor = element_blank())
    anterior <- escenario_guardado()
    if (!is.null(anterior)) {
      curva_anterior <- beta_curva(anterior[["alpha"]], anterior[["beta"]])
      curva_anterior$densidad <- pmin(curva_anterior$y, max(8, stats::quantile(curva_anterior$y, .98, na.rm = TRUE) * 2))
      g <- g + geom_line(data = curva_anterior, aes(x, densidad), inherit.aes = FALSE,
                         color = "#8659A5", linetype = "longdash", linewidth = 1)
    }
    adaptar_grafico(g, "explorar_grafico")
  }, res = 110)

  output$explorar_lectura <- renderUI({
    a <- input$explorar_alpha; b <- input$explorar_beta; u <- input$explorar_umbral
    req(is.finite(a), is.finite(b), is.finite(u))
    forma <- if (a < 1 && b < 1) "Se concentra cerca de ambos extremos." else if (a == b) {
      "Es simetrica alrededor de 0.5."
    } else if (a > b) "Se concentra hacia valores altos." else "Se concentra hacia valores bajos."
    guardado <- escenario_guardado()
    tagList(
      div(class = "explore-number", sprintf("%.1f%%", 100 * stats::pbeta(u, a, b))),
      p("Probabilidad acumulada hasta ", format(u, nsmall = 2), "."),
      p(class = "explore-insight", forma),
      p(class = "small text-secondary", if (is.null(guardado))
        "Guarde esta curva para compararla con otra." else
        paste0("Linea violeta: a = ", guardado[["alpha"]], ", b = ", guardado[["beta"]], "."))
    )
  })

  output$explorar_reto <- renderUI({
    a <- input$explorar_alpha; b <- input$explorar_beta
    req(is.finite(a), is.finite(b))
    objetivo <- input$reto_forma
    logrado <- switch(objetivo, simetrica = abs(a - b) < 0.01,
                      derecha = stats::pbeta(.7, a, b) < .35,
                      extremos = a < 1 && b < 1, FALSE)
    div(class = if (logrado) "reto-exito" else "reto-pendiente",
        if (logrado) "Reto logrado. Pruebe otra forma." else "Mueva los controles para cumplir el reto.")
  })
  esperar_dimensiones_plot <- function(id) {
    ancho <- session$clientData[[paste0("output_", id, "_width")]]
    alto <- session$clientData[[paste0("output_", id, "_height")]]
    req(length(ancho) == 1L && is.finite(ancho) && ancho > 0,
        length(alto) == 1L && is.finite(alto) && alto > 0)
  }

  
  parametros <- reactive({
    a <- suppressWarnings(as.numeric(input$alpha))
    b <- suppressWarnings(as.numeric(input$beta_shape))
    validate(need(length(a) == 1 && is.finite(a) && a > 0, "Ingrese α como un número finito mayor que cero."))
    validate(need(length(b) == 1 && is.finite(b) && b > 0, "Ingrese β como un número finito mayor que cero."))
    list(alpha = a, beta = b)
  })

  
  probabilidad <- reactive({
    par <- parametros()
    tipo <- input$tipo_prob
    if (tipo == "izquierda") {
      sup <- suppressWarnings(as.numeric(input$lim_sup))
      validate(need(length(sup) == 1 && is.finite(sup) && sup >= 0 && sup <= 1, "El límite b debe estar entre 0 y 1."))
      inf <- 0; etiqueta <- paste0("P(X ≤ ", fmt_num(sup, 5), ")")
      p <- stats::pbeta(sup, par$alpha, par$beta)
    } else if (tipo == "derecha") {
      inf <- suppressWarnings(as.numeric(input$lim_inf))
      validate(need(length(inf) == 1 && is.finite(inf) && inf >= 0 && inf <= 1, "El límite a debe estar entre 0 y 1."))
      sup <- 1; etiqueta <- paste0("P(X ≥ ", fmt_num(inf, 5), ")")
      p <- stats::pbeta(inf, par$alpha, par$beta, lower.tail = FALSE)
    } else {
      inf <- suppressWarnings(as.numeric(input$lim_inf))
      sup <- suppressWarnings(as.numeric(input$lim_sup))
      validate(need(length(inf) == 1 && is.finite(inf) && inf >= 0 && inf <= 1, "El límite inferior debe estar entre 0 y 1."))
      validate(need(length(sup) == 1 && is.finite(sup) && sup >= 0 && sup <= 1, "El límite superior debe estar entre 0 y 1."))
      validate(need(inf <= sup, "El límite inferior a debe ser menor o igual que el límite superior b."))
      p <- beta_intervalo(inf, sup, par$alpha, par$beta)
      etiqueta <- paste0("P(", fmt_num(inf, 5), " ≤ X ≤ ", fmt_num(sup, 5), ")")
    }
    list(inferior = inf, superior = sup, p = p, etiqueta = etiqueta)
  })

  resumen <- reactive({
    par <- parametros()
    beta_resumen(par$alpha, par$beta)
  })

  cuantil <- reactive({
    par <- parametros()
    p <- suppressWarnings(as.numeric(input$cuantil_p))
    validate(need(length(p) == 1 && is.finite(p) && p >= 0 && p <= 1, "El percentil p debe estar entre 0 y 1."))
    stats::qbeta(p, par$alpha, par$beta)
  })

  
  escenarios_comparacion <- reactive({
    par <- parametros()
    b_a <- suppressWarnings(as.numeric(input$comp_alpha_b))
    b_b <- suppressWarnings(as.numeric(input$comp_beta_b))
    c_a <- suppressWarnings(as.numeric(input$comp_alpha_c))
    c_b <- suppressWarnings(as.numeric(input$comp_beta_c))
    validate(need(length(b_a) == 1 && is.finite(b_a) && b_a > 0 &&
                  length(b_b) == 1 && is.finite(b_b) && b_b > 0,
                  "Los parámetros α y β del escenario B deben ser positivos y finitos."))
    validate(need(length(c_a) == 1 && is.finite(c_a) && c_a > 0 &&
                  length(c_b) == 1 && is.finite(c_b) && c_b > 0,
                  "Los parámetros α y β del escenario C deben ser positivos y finitos."))
    data.frame(
      escenario = c(
        paste0("A · Actual Beta(", fmt_num(par$alpha, 4), ", ", fmt_num(par$beta, 4), ")"),
        paste0("B · Beta(", fmt_num(b_a, 4), ", ", fmt_num(b_b, 4), ")"),
        paste0("C · Beta(", fmt_num(c_a, 4), ", ", fmt_num(c_b, 4), ")")
      ),
      alpha = c(par$alpha, b_a, c_a),
      beta = c(par$beta, b_b, c_b),
      check.names = FALSE
    )
  })

  tabla_comparativa <- reactive({
    escenarios <- escenarios_comparacion()
    prob <- probabilidad()
    filas <- lapply(seq_len(nrow(escenarios)), function(i) {
      a <- escenarios$alpha[i]; b <- escenarios$beta[i]
      r <- beta_resumen(a, b)
      p <- beta_intervalo(prob$inferior, prob$superior, a, b)
      data.frame(
        Escenario = escenarios$escenario[i],
        Alfa = fmt_num(a), Beta = fmt_num(b),
        Media = fmt_num(r$media), Desviacion = fmt_num(r$desviacion),
        Moda = r$moda_texto, Probabilidad = fmt_num(p),
        check.names = FALSE
      )
    })
    do.call(rbind, filas)
  })

  output$comp_a_text <- renderText({
    escenarios <- escenarios_comparacion()
    r <- beta_resumen(escenarios$alpha[1], escenarios$beta[1])
    paste0(escenarios$escenario[1], " · E(X) = ", fmt_num(r$media),
           " · DE = ", fmt_num(r$desviacion))
  })
  output$comp_prob_label <- renderText(paste0("Probabilidad comparada: ", probabilidad()$etiqueta))
  output$tabla_comparacion <- renderTable(tabla_comparativa(), striped = TRUE, hover = TRUE, spacing = "s")
  output$grafico_comparacion <- renderPlot({
    esperar_dimensiones_plot("grafico_comparacion")
    adaptar_grafico(crear_grafico_comparacion(escenarios_comparacion()), "grafico_comparacion")
  }, res = 110)
  output$descargar_comparacion <- downloadHandler(
    filename = function() paste0("comparacion_beta_", Sys.Date(), ".csv"),
    content = function(file) utils::write.csv(tabla_comparativa(), file, row.names = FALSE, fileEncoding = "UTF-8")
  )

  
  observeEvent(input$ejemplo, {
    updateNumericInput(session, "alpha", value = 4)
    updateNumericInput(session, "beta_shape", value = 2)
    updateSelectInput(session, "tipo_prob", selected = "intervalo")
    updateNumericInput(session, "lim_inf", value = 0.2)
    updateNumericInput(session, "lim_sup", value = 0.7)
    updateNumericInput(session, "cuantil_p", value = 0.9)
  })

  
  output$media_txt <- renderText(fmt_num(resumen()$media, 7))
  output$media_formula <- renderText("α / (α + β)")
  output$varianza_txt <- renderText(fmt_num(resumen()$varianza, 7))
  output$sd_txt <- renderText(paste0("Desviación estándar: ", fmt_num(resumen()$desviacion, 7)))
  output$prob_txt <- renderText(paste0(fmt_num(probabilidad()$p, 7), "  (", fmt_num(100 * probabilidad()$p, 5), "%)"))
  output$prob_label <- renderText(probabilidad()$etiqueta)
  output$cuantil_txt <- renderText(fmt_num(cuantil(), 7))
  output$cuantil_label <- renderText(paste0("qbeta(", fmt_num(input$cuantil_p, 5), ")"))

  output$tabla_forma <- renderTable({
    par <- parametros(); r <- resumen()
    data.frame(Propiedad = c("Parámetros", "Forma", "Moda", "Asimetría", "Dominio"),
               Resultado = c(paste0("α = ", fmt_num(par$alpha), "; β = ", fmt_num(par$beta)),
                             r$forma, r$moda_texto, fmt_num(r$asimetria), "0 ≤ X ≤ 1"),
               check.names = FALSE)
  }, striped = TRUE, spacing = "s")

  output$tabla_resumen <- renderTable({
    par <- parametros(); r <- resumen()
    data.frame(
      Medida = c("Media", "Varianza", "Desviación estándar", "Moda", "Asimetría de Fisher", "Exceso de curtosis", "log B(α, β)"),
      Resultado = c(fmt_num(r$media), fmt_num(r$varianza), fmt_num(r$desviacion), r$moda_texto,
                     fmt_num(r$asimetria), fmt_num(r$exceso_curtosis), fmt_num(r$log_beta)),
      Formula = c("α / (α + β)", "αβ / [(α + β)²(α + β + 1)]", "√Var(X)",
                  "Interior si α > 1 y β > 1; revisar extremos en otros casos",
                  "2(beta - a) sqrt(a + beta + 1) / [(a + beta + 2) sqrt(a beta)]",
                  "6[(a - beta)^2(a + beta + 1) - a beta(a + beta + 2)] / [a beta(a + beta + 2)(a + beta + 3)]", "lgamma(a) + lgamma(beta) - lgamma(a + beta)"),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, spacing = "s")

  output$interpretacion <- renderUI({
    r <- resumen(); prob <- probabilidad()
    tagList(
      p(tags$b("Forma: "), r$forma),
      p(tags$b("Moda: "), r$moda_texto),
      p(tags$b("Probabilidad: "), prob$etiqueta, " = ", fmt_num(prob$p), " (", fmt_num(prob$p * 100, 5), "%)."),
      if (parametros()$alpha < 1 || parametros()$beta < 1)
        p(class = "text-warning", "Al menos un extremo tiene densidad no acotada. La probabilidad sigue siendo válida; una densidad infinita en un punto no implica probabilidad infinita.")
    )
  })

  output$grafico_beta <- renderPlot({
    esperar_dimensiones_plot("grafico_beta")
    par <- parametros(); prob <- probabilidad(); r <- resumen()
    adaptar_grafico(crear_grafico_beta(par$alpha, par$beta, prob$inferior, prob$superior, r), "grafico_beta")
  }, res = 110)

  output$pasos_calculo <- renderUI({
    par <- parametros(); prob <- probabilidad(); r <- resumen(); q <- cuantil()
    tagList(
      tags$ol(
        tags$li(HTML(paste0("Parámetros: α = <b>", fmt_num(par$alpha), "</b> y β = <b>", fmt_num(par$beta), "</b>. Ambos deben ser positivos."))),
        tags$li(HTML(paste0("Esperanza: E(X) = α/(α+β) = <b>", fmt_num(r$media), "</b>."))),
        tags$li(HTML(paste0("Varianza: Var(X) = αβ/[(α+β)²(α+β+1)] = <b>", fmt_num(r$varianza), "</b>."))),
        tags$li(HTML(paste0("Probabilidad: <b>", prob$etiqueta, " = ", fmt_num(prob$p), "</b>. Se evalúa mediante la beta incompleta regularizada."))),
        tags$li(HTML(paste0("Cuantil: qbeta(p, α, β) = <b>", fmt_num(q), "</b>, donde p = ", fmt_num(input$cuantil_p), ".")))
      ),
      p("La línea verde marca la esperanza. El área naranja representa la probabilidad seleccionada; en las colas se usa una resta estable para reducir pérdida de precisión.")
    )
  })

  output$solucion_ejercicio <- renderUI({
    tagList(
      tags$ol(
        tags$li(HTML("Para α = 4 y β = 2, B(4,2) = Γ(4)Γ(2)/Γ(6) = 1/20.")),
        tags$li(HTML("Densidad: f(x) = 20x³(1−x), para 0 < x < 1.")),
        tags$li(HTML("Esperanza: E(X) = 4/(4+2) = <b>2/3 ≈ 0.6667</b>.")),
        tags$li(HTML("Varianza: 4·2 / [(4+2)²(4+2+1)] = 8/252 = <b>2/63 ≈ 0.031746</b>. La desviación estándar es aproximadamente 0.1782.")),
        tags$li(HTML("Moda: (4−1)/(4+2−2) = <b>0.75</b>.")),
        tags$li(HTML("Integrando, F(x) = 5x⁴ − 4x⁵. Entonces F(0.7) = 0.52822 y F(0.2) = 0.00672.")),
        tags$li(HTML("P(0.2 ≤ X ≤ 0.7) = F(0.7) − F(0.2) = 0.52822 − 0.00672 = <b>0.5215 = 52.15%</b>.")),
        tags$li(HTML("En R se verifica con pbeta(0.7, 4, 2) − pbeta(0.2, 4, 2). La gráfica muestra ese intervalo sombreado."))
      ),
      div(class = "formula", HTML("Lectura: bajo Beta(4,2), cerca de 52 de cada 100 observaciones caen entre 0.2 y 0.7."))
    )
  })

  
  simulacion <- eventReactive(input$simular, {
    par <- parametros()
    n <- suppressWarnings(as.numeric(input$n_sim))
    semilla <- suppressWarnings(as.numeric(input$semilla))
    validate(need(length(n) == 1 && is.finite(n) && n >= 50 && n <= 200000 && n == floor(n),
                   "El tamaño debe ser un entero entre 50 y 200 000."))
    validate(need(length(semilla) == 1 && is.finite(semilla) && semilla >= 0 &&
                  semilla <= 2147483647 && semilla == floor(semilla),
                  "La semilla debe ser un entero no negativo."))
    set.seed(as.integer(semilla))
    x <- stats::rbeta(as.integer(n), par$alpha, par$beta)
    list(x = x, alpha = par$alpha, beta = par$beta, semilla = as.integer(semilla))
  }, ignoreInit = TRUE)

  output$tabla_sim <- renderTable({
    sim <- simulacion()
    data.frame(
      Estadistico = c("n", "Media muestral", "Desviación estándar", "Mínimo", "Mediana", "Máximo", "Media teórica"),
      Valor = c(length(sim$x), fmt_num(mean(sim$x)), fmt_num(stats::sd(sim$x)), fmt_num(min(sim$x)),
                fmt_num(stats::median(sim$x)), fmt_num(max(sim$x)),
                fmt_num(beta_resumen(sim$alpha, sim$beta)$media))
    )
  }, striped = TRUE, spacing = "s")

  output$grafico_sim <- renderPlot({
    esperar_dimensiones_plot("grafico_sim")
    sim <- simulacion()
    curva <- beta_curva(sim$alpha, sim$beta)
    adaptar_grafico(    ggplot(data.frame(x = sim$x), aes(x = x)) +
      geom_histogram(aes(y = after_stat(density)), bins = 35, fill = "#84b6c2", color = "white") +
      geom_line(data = curva, aes(x = x, y = y), color = "#c4513b", linewidth = 1) +
      coord_cartesian(xlim = c(0, 1)) +
      labs(title = "Muestra simulada y densidad teórica", x = "Valor", y = "Densidad",
           caption = if (isTRUE(curva$recortado[1])) "Pico recortado solo en el gráfico para mejorar la lectura." else NULL) +
      theme_minimal(base_size = 12), "grafico_sim")
  }, res = 110)

  output$grafico_ecdf <- renderPlot({
    esperar_dimensiones_plot("grafico_ecdf")
    sim <- simulacion()
    adaptar_grafico(    ggplot(data.frame(x = sim$x), aes(x = x)) +
      stat_ecdf(geom = "step", color = "#176b87", linewidth = 1) +
      stat_function(fun = stats::pbeta, args = list(shape1 = sim$alpha, shape2 = sim$beta),
                    color = "#c4513b", linewidth = 1, n = 500) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      labs(title = "Empírica (escalón) y teórica (línea)", x = "Valor", y = "Probabilidad acumulada") +
      theme_minimal(base_size = 12), "grafico_ecdf")
  }, res = 110)

  output$descargar_muestra <- downloadHandler(
    filename = function() paste0("muestra_beta_", Sys.Date(), ".csv"),
    content = function(file) utils::write.csv(data.frame(x = simulacion()$x), file, row.names = FALSE)
  )

  
  datos_csv <- reactive({
    req(input$archivo_csv)
    tryCatch(
      list(data = utils::read.csv(input$archivo_csv$datapath, check.names = TRUE,
                                  stringsAsFactors = FALSE), error = NULL),
      error = function(e) list(data = NULL, error = conditionMessage(e))
    )
  })

  output$selector_columna <- renderUI({
    if (!is.null(input$datos_teclado) && nzchar(trimws(input$datos_teclado))) return(NULL)
    req(input$archivo_csv)
    d <- datos_csv()
    if (!is.null(d$error)) return(tags$p(class = "text-danger", paste("No se pudo leer el CSV:", d$error)))
    numericas <- names(d$data)[vapply(d$data, is.numeric, logical(1))]
    if (!length(numericas)) return(tags$p(class = "text-danger", "El CSV no contiene columnas numéricas."))
    selectInput("columna_datos", "Columna de proporciones", choices = numericas)
  })

  
  
  datos_beta <- reactive({
    manual <- if (is.null(input$datos_teclado)) "" else trimws(input$datos_teclado)
    if (nzchar(manual)) {
      x <- parsear_datos_manual(manual)
      if (length(x) < 3) stop("Escriba al menos 3 observaciones numéricas para estimar la distribución.", call. = FALSE)
      fuera <- which(x <= 0 | x >= 1)
      if (length(fuera)) {
        stop(paste0("Los datos deben estar estrictamente entre 0 y 1. Revise las posiciones: ",
                    paste(utils::head(fuera, 6), collapse = ", "), "."), call. = FALSE)
      }
      return(list(x = x, faltantes = 0, fuente = "Entrada por teclado"))
    }

    if (is.null(input$archivo_csv)) return(list(esperando = TRUE))
    d <- datos_csv()
    if (!is.null(d$error)) stop(paste("Error al leer el archivo:", d$error), call. = FALSE)
    if (is.null(input$columna_datos) || !input$columna_datos %in% names(d$data)) {
      stop("Seleccione una columna numérica del CSV.", call. = FALSE)
    }
    x_original <- d$data[[input$columna_datos]]
    faltantes <- sum(!is.finite(x_original))
    x <- x_original[is.finite(x_original)]
    if (length(x) < 3) stop("Se requieren al menos 3 observaciones numéricas válidas.", call. = FALSE)
    fuera <- which(x <= 0 | x >= 1)
    if (length(fuera)) {
      stop("La Beta estándar requiere valores estrictamente entre 0 y 1. Hay ceros, unos o valores fuera del soporte.", call. = FALSE)
    }
    list(x = x, faltantes = faltantes, fuente = paste0("CSV · columna ", input$columna_datos))
  })

  ajuste_datos <- reactive({
    tryCatch({
      dat <- datos_beta()
      if (isTRUE(dat$esperando)) return(list(fit = NULL, data = NULL, error = NULL, esperando = TRUE))
      list(fit = ajustar_beta_mle(dat$x), data = dat, error = NULL, esperando = FALSE)
    }, error = function(e) list(fit = NULL, data = NULL, error = conditionMessage(e), esperando = FALSE))
  })

  output$mensaje_ajuste <- renderUI({
    res <- ajuste_datos()
    if (isTRUE(res$esperando)) return(tags$p(class = "text-secondary", "Ingrese observaciones por teclado o seleccione un archivo CSV."))
    if (!is.null(res$error)) return(tags$p(class = "text-danger", res$error))
    txt <- paste0("Fuente: ", res$data$fuente, " · n válido: ", length(res$data$x),
                  " · excluidos por NA/Inf: ", res$data$faltantes, ".")
    if (res$fit$convergence != 0) txt <- paste(txt, "El optimizador terminó con una advertencia de convergencia.")
    if (res$fit$en_limite) txt <- paste(txt, "Una estimación alcanzó el límite numérico del ajuste; revise los datos y el modelo.")
    tags$p(txt)
  })

  output$tabla_ajuste <- renderTable({
    res <- ajuste_datos()
    if (isTRUE(res$esperando)) return(data.frame(Estado = "Ingrese al menos 3 datos para ver la estimación."))
    validate(need(is.null(res$error), res$error))
    fit <- res$fit; x <- sort(res$data$x); n <- length(x)
    f <- stats::pbeta(x, fit$alpha, fit$beta)
    i <- seq_len(n)
    d_ks <- max(c(i / n - f, f - (i - 1) / n))
    formato_ic <- function(ic) paste0("[", fmt_num(ic[1]), ", ", fmt_num(ic[2]), "]")
    data.frame(
      Medida = c("α estimado (MLE)", "IC 95% de α", "β estimado (MLE)", "IC 95% de β",
                 "Log-verosimilitud", "AIC", "BIC", "D de Kolmogórov-Smirnov"),
      Resultado = c(fmt_num(fit$alpha), formato_ic(fit$ci_alpha), fmt_num(fit$beta), formato_ic(fit$ci_beta),
                    fmt_num(fit$logLik), fmt_num(4 - 2 * fit$logLik),
                    fmt_num(log(n) * 2 - 2 * fit$logLik), fmt_num(d_ks))
    )
  }, striped = TRUE, spacing = "s")

  output$grafico_ajuste <- renderPlot({
    res <- ajuste_datos()
    if (isTRUE(res$esperando)) return(NULL)
    validate(need(is.null(res$error), res$error))
    esperar_dimensiones_plot("grafico_ajuste")
    fit <- res$fit; x <- res$data$x
    curva <- beta_curva(fit$alpha, fit$beta)
    adaptar_grafico(    ggplot(data.frame(x = x), aes(x = x)) +
      geom_histogram(aes(y = after_stat(density)), bins = 30, fill = "#84b6c2", color = "white") +
      geom_line(data = curva, aes(x = x, y = y), color = "#c4513b", linewidth = 1) +
      coord_cartesian(xlim = c(0, 1)) +
      labs(title = paste0("Ajuste Beta MLE: α = ", fmt_num(fit$alpha, 5), ", β = ", fmt_num(fit$beta, 5)),
           x = "Observación", y = "Densidad",
           caption = if (isTRUE(curva$recortado[1])) "Pico recortado solo en el gráfico para mejorar la lectura." else NULL) +
      theme_minimal(base_size = 12), "grafico_ajuste")
  }, res = 110)

  
  script_actual <- reactive({
    par <- parametros(); prob <- probabilidad()
    p <- suppressWarnings(as.numeric(input$cuantil_p))
    if (!is.finite(p) || p < 0 || p > 1) p <- 0.9
    a_txt <- sprintf("%.15g", par$alpha); b_txt <- sprintf("%.15g", par$beta)
    lo_txt <- sprintf("%.15g", prob$inferior); hi_txt <- sprintf("%.15g", prob$superior)
    p_txt <- sprintf("%.15g", p)
    paste0(
      "# ======================================================================\n",
      "# DISTRIBUCIÓN BETA: cálculo reproducible en R base\n",
      "# Cada bloque está comentado para que pueda modificarse por separado.\n",
      "# ======================================================================\n\n",
      "# BLOQUE 1. Parámetros del modelo y del problema\n",
      "alpha <- ", a_txt, "       # Parámetro de forma alfa (debe ser > 0)\n",
      "beta_shape <- ", b_txt, "   # Parámetro de forma beta (debe ser > 0)\n",
      "lower <- ", lo_txt, "       # Límite inferior del intervalo\n",
      "upper <- ", hi_txt, "       # Límite superior del intervalo\n",
      "percentile_p <- ", p_txt, " # Probabilidad acumulada del cuantil\n\n",
      "# Validación: evita calcular con entradas inválidas.\n",
      "if (!is.finite(alpha) || alpha <= 0 || !is.finite(beta_shape) || beta_shape <= 0) {\n",
      "  stop('alpha y beta_shape deben ser positivos y finitos')\n",
      "}\n",
      "if (lower < 0 || upper > 1 || lower > upper) stop('Revise el intervalo [lower, upper]')\n\n",
      "# BLOQUE 2. Medidas teóricas de la distribución\n",
      "escala <- max(alpha, beta_shape)\n",
      "p_forma <- (alpha / escala) / (alpha / escala + beta_shape / escala)\n",
      "q_forma <- (beta_shape / escala) / (alpha / escala + beta_shape / escala)\n",
      "log_suma <- log(escala) + log(alpha / escala + beta_shape / escala)\n",
      "log_suma_mas_uno <- if (log_suma > 0) log_suma + log1p(exp(-log_suma)) else log1p(exp(log_suma))\n",
      "media <- p_forma\n",
      "varianza <- exp(log(p_forma) + log(q_forma) - log_suma_mas_uno)\n",
      "desviacion_estandar <- sqrt(varianza)\n",
      "inversa_suma <- exp(-log_suma)\n",
      "moda <- if (alpha > 1 && beta_shape > 1) (p_forma - inversa_suma) / (1 - 2 * inversa_suma) else NA_real_\n",
      "cat('Media =', media, '\\nVarianza =', varianza, '\\nDesviación =', desviacion_estandar, '\\nModa interior =', moda, '\\n')\n\n",
      "# BLOQUE 3. Probabilidad exacta mediante pbeta()\n",
      "# pbeta() evalúa la beta incompleta regularizada con métodos numéricos.\n",
      "logdiff <- function(log_big, log_small) {\n",
      "  if (is.infinite(log_small) && log_small < 0) return(exp(log_big))\n",
      "  exp(log_big + log(-expm1(min(0, log_small - log_big))))\n",
      "}\n",
      "if (lower == upper) {\n",
      "  probabilidad <- 0\n",
      "} else if (lower == 0) {\n",
      "  probabilidad <- pbeta(upper, alpha, beta_shape)\n",
      "} else if (upper == 1) {\n",
      "  probabilidad <- pbeta(lower, alpha, beta_shape, lower.tail = FALSE)\n",
      "} else if (pbeta(lower + (upper - lower) / 2, alpha, beta_shape) <= 0.5) {\n",
      "  probabilidad <- logdiff(pbeta(upper, alpha, beta_shape, log.p = TRUE),\n",
      "                          pbeta(lower, alpha, beta_shape, log.p = TRUE))\n",
      "} else {\n",
      "  probabilidad <- logdiff(pbeta(lower, alpha, beta_shape, lower.tail = FALSE, log.p = TRUE),\n",
      "                          pbeta(upper, alpha, beta_shape, lower.tail = FALSE, log.p = TRUE))\n",
      "}\n",
      "cat('Probabilidad =', probabilidad, ' (', 100 * probabilidad, '%)\\n')\n\n",
      "# BLOQUE 4. Cuantil: encuentra c tal que P(X <= c) = percentile_p\n",
      "corte <- qbeta(percentile_p, alpha, beta_shape)\n",
      "cat('Cuantil =', corte, '\\n')\n\n",
      "# BLOQUE 5. Gráfico de densidad y área del intervalo\n",
      "x <- seq(1e-6, 1 - 1e-6, length.out = 1200)\n",
      "densidad <- dbeta(x, alpha, beta_shape)\n",
      "plot(x, densidad, type = 'l', lwd = 2, col = '#176b87',\n",
      "     xlab = 'x', ylab = 'Densidad', main = 'Distribución Beta')\n",
      "en_intervalo <- x >= max(lower, min(x)) & x <= min(upper, max(x))\n",
      "if (sum(en_intervalo) >= 2) {\n",
      "  xi <- x[en_intervalo]; yi <- densidad[en_intervalo]\n",
      "  polygon(c(xi[1], xi, xi[length(xi)]), c(0, yi, 0),\n",
      "          col = rgb(0.88, 0.42, 0.30, 0.35), border = NA)\n",
      "  lines(x, densidad, lwd = 2, col = '#176b87')\n",
      "}\n",
      "abline(v = media, col = '#2d8a67', lty = 2, lwd = 2)\n",
      "legend('topright', c('Densidad', 'Media'), col = c('#176b87', '#2d8a67'), lty = c(1, 2), bty = 'n')\n\n",
      "# BLOQUE 6. Simulación reproducible para comprobar el modelo\n",
      "set.seed(2026)\n",
      "muestra <- rbeta(2000, alpha, beta_shape)\n",
      "print(summary(muestra))\n",
      "hist(muestra, probability = TRUE, breaks = 30, col = 'grey85',\n",
      "     main = 'Muestra simulada', xlab = 'x')\n",
      "curve(dbeta(x, alpha, beta_shape), from = 1e-6, to = 1 - 1e-6,\n",
      "      add = TRUE, col = '#c4513b', lwd = 2)\n"
    )
  })

  output$codigo_texto <- renderText(script_actual())
  output$descargar_codigo <- downloadHandler(
    filename = function() paste0("codigo_beta_", Sys.Date(), ".R"),
    content = function(file) writeLines(script_actual(), file, useBytes = TRUE)
  )

  
  output$descargar_resumen <- downloadHandler(
    filename = function() paste0("resumen_beta_", Sys.Date(), ".csv"),
    content = function(file) {
      par <- parametros(); r <- resumen(); prob <- probabilidad()
      tabla <- data.frame(
        medida = c("alpha", "beta", "media", "varianza", "desviacion_estandar", "asimetria",
                   "exceso_curtosis", "probabilidad", "percentil_p", "cuantil"),
        valor = c(par$alpha, par$beta, r$media, r$varianza, r$desviacion, r$asimetria,
                  r$exceso_curtosis, prob$p, input$cuantil_p, cuantil())
      )
      utils::write.csv(tabla, file, row.names = FALSE, fileEncoding = "UTF-8")
    }
  )

  output$descargar_grafico <- downloadHandler(
    filename = function() paste0("densidad_beta_", Sys.Date(), ".png"),
    content = function(file) {
      par <- parametros(); prob <- probabilidad(); r <- resumen()
      ggplot2::ggsave(file, plot = crear_grafico_beta(par$alpha, par$beta, prob$inferior, prob$superior, r),
                      width = 10, height = 6, units = "in", dpi = 300, bg = "white")
    }
  )
}




ui <- page_sidebar(
  title = "Laboratorio de la distribución Beta",
  theme = bs_theme(
    version = 5, bootswatch = "flatly", bg = "#F3F6FA", fg = "#1B2A3A",
    primary = "#147D8B", secondary = "#61758A", success = "#21856A",
    info = "#3679B7", warning = "#B87932", danger = "#B94B55"
  ),
  
  fillable = FALSE,
  sidebar = sidebar(
    width = 335,
    title = "Panel de análisis",
    p(class = "text-secondary", "Modifique los parámetros y explore la distribución en tiempo real."),
    numericInput("alpha", HTML("Parámetro de forma α"), value = 4, min = 0.000001, step = 0.25),
    numericInput("beta_shape", HTML("Parámetro de forma β"), value = 2, min = 0.000001, step = 0.25),
    actionButton("ejemplo", "Cargar ejemplo guiado", class = "btn-outline-primary w-100"),
    hr(),
    selectInput(
      "tipo_prob", "Probabilidad que desea calcular",
      choices = c(
        "Acumulada: P(X ≤ b)" = "izquierda",
        "Cola derecha: P(X ≥ a)" = "derecha",
        "Entre dos valores: P(a ≤ X ≤ b)" = "intervalo"
      )
    ),
    conditionalPanel(
      "input.tipo_prob == 'derecha' || input.tipo_prob == 'intervalo'",
      numericInput("lim_inf", "Límite inferior a", value = 0.20, min = 0, max = 1, step = 0.01)
    ),
    conditionalPanel(
      "input.tipo_prob == 'izquierda' || input.tipo_prob == 'intervalo'",
      numericInput("lim_sup", "Límite superior b", value = 0.70, min = 0, max = 1, step = 0.01)
    ),
    numericInput("cuantil_p", "Percentil acumulado p", value = 0.90, min = 0, max = 1, step = 0.01),
    p(class = "text-secondary small", "El percentil calcula c tal que P(X ≤ c) = p."),
    hr(),
    p(class = "small mb-0", "Soporte de X: [0, 1]. Los parámetros α y β deben ser positivos.")
  ),
  tags$head(tags$style(HTML("
    :root { color-scheme: light; }
    html, body { min-height: 100%; height: auto !important; }
    body { min-width: 0; overflow-x: hidden; overflow-y: auto; font-family: Inter, 'Segoe UI', system-ui, sans-serif; background: #F3F6FA; color: #1B2A3A; }
    .navbar { min-height: 68px; background: linear-gradient(112deg, #102A43 0%, #14546B 58%, #147D8B 100%) !important; border: 0; box-shadow: 0 5px 18px rgba(16,42,67,.18); }
    .navbar .navbar-brand, .bslib-page-title { display: flex; align-items: center; gap: .6rem; color: #fff !important; font-weight: 750; letter-spacing: -.02em; }
    .navbar .navbar-brand::before { content: 'β'; display: inline-grid; place-items: center; width: 34px; height: 34px; border: 1px solid rgba(255,255,255,.24); border-radius: 10px; background: rgba(255,255,255,.12); color: #A7E6DF; font-size: 1.22rem; font-weight: 800; }
    .bslib-sidebar-layout > .sidebar { background: linear-gradient(165deg, #102A43 0%, #163F59 62%, #18596B 100%); color: #F0F6FA; border: 0; box-shadow: 5px 0 22px rgba(16,42,67,.10); }
    .bslib-sidebar-layout > .sidebar h2, .bslib-sidebar-layout > .sidebar h3 { color: #fff; font-weight: 750; }
    .bslib-sidebar-layout > .sidebar label, .bslib-sidebar-layout > .sidebar .form-label { color: #E8F1F6; font-weight: 650; }
    .bslib-sidebar-layout > .sidebar .text-secondary { color: #C4D7E2 !important; }
    .bslib-sidebar-layout > .sidebar .form-control, .bslib-sidebar-layout > .sidebar .form-select { background-color: #fff; color: #19344C; border: 1px solid #C8D8E3; border-radius: 10px; min-height: 42px; }
    .bslib-sidebar-layout > .sidebar .form-control:focus, .bslib-sidebar-layout > .sidebar .form-select:focus { border-color: #54C3C0; box-shadow: 0 0 0 .22rem rgba(84,195,192,.22); }
    .bslib-sidebar-layout > .sidebar hr { border-color: rgba(226,239,247,.24); opacity: 1; }
    .bslib-sidebar-layout > .sidebar .btn { background: linear-gradient(100deg, #25A3A2, #39B2A7); border: 0; color: #fff; border-radius: 10px; font-weight: 700; box-shadow: 0 5px 12px rgba(7,24,38,.18); }
    .bslib-sidebar-layout > .sidebar .btn:hover { background: linear-gradient(100deg, #168B91, #249C98); transform: translateY(-1px); }
    .bslib-sidebar-layout { width: 100%; min-width: 0; max-width: 100%; }
    .bslib-sidebar-layout > .main { min-width: 0; max-width: 100%; overflow: visible; padding: 1.25rem clamp(1rem, 2vw, 2rem) 2rem; }
    .tab-content, .tab-pane, .navset-card-tab, .bslib-grid { width: 100%; min-width: 0; max-width: 100%; }
    .card { width: 100%; min-width: 0; max-width: 100%; border: 1px solid #E0E8EF; border-radius: 15px; box-shadow: 0 5px 18px rgba(29,55,79,.055); overflow: hidden; }
    .card-header { background: #fff; border-bottom: 1px solid #EDF1F5; color: #243B53; font-size: 1rem; font-weight: 720; padding: .95rem 1.1rem; }
    .card-body { color: #33475B; }
    .page-grid { display: grid; width: 100%; min-width: 0; gap: 1rem; align-items: stretch; }
    .page-grid > * { min-width: 0; max-width: 100%; }
    .content-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); }
    .kpi-grid { grid-template-columns: repeat(4, minmax(0, 1fr)); }
    .compare-grid { grid-template-columns: repeat(3, minmax(0, 1fr)); }
    .nav-tabs { gap: .35rem; border-bottom: 1px solid #DDE6ED; padding: .25rem .3rem 0; }
    .nav-tabs .nav-link { border: 0; border-radius: 10px 10px 0 0; color: #526A80; font-weight: 650; padding: .75rem .9rem; }
    .nav-tabs .nav-link:hover { color: #147D8B; background: #EAF4F5; }
    .nav-tabs .nav-link.active { color: #116A78; background: #fff; box-shadow: inset 0 3px 0 #23A2A0; }
    .metric-card { position: relative; border-top: 4px solid var(--metric-color, #147D8B); }
    .metric-card .card-header { border-bottom: 0; padding-bottom: .55rem; }
    .metric-card .card-body { padding-top: .35rem; }
    .metric-teal { --metric-color: #15928F; }
    .metric-blue { --metric-color: #3977B9; }
    .metric-green { --metric-color: #32916B; }
    .metric-amber { --metric-color: #C2843C; }
    .metric-heading { display: flex; align-items: center; gap: .65rem; }
    .metric-symbol { display: inline-flex; align-items: center; justify-content: center; width: 34px; height: 34px; border-radius: 10px; background: #E6F4F2; color: var(--metric-color); font-size: 1.05rem; font-weight: 800; }
    .metric-blue .metric-symbol { background: #EAF1FA; }
    .metric-green .metric-symbol { background: #E7F4ED; }
    .metric-amber .metric-symbol { background: #FBF1E4; }
    .metric { font-size: clamp(1.45rem, 2vw, 1.9rem); line-height: 1.2; font-weight: 780; color: #17324D; letter-spacing: -.025em; }
    .formula { background: linear-gradient(100deg, #EAF5F5, #F1F6FA); border-left: 4px solid #15928F; padding: .9rem 1rem; border-radius: 8px; color: #23465A; }
    .formula-grid { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: .8rem; width: 100%; min-width: 0; }
    .formula-grid > * { min-width: 0; }
    .formula-card { min-width: 0; padding: .9rem 1rem; border: 1px solid #DCE6ED; border-radius: 12px; background: #fff; }
    .formula-card h4 { margin: 0 0 .55rem; color: #147D8B; font-size: .97rem; font-weight: 750; }
    .formula-equation { padding: .7rem .8rem; border-radius: 8px; background: #F2F7F8; color: #17324D; font-family: ui-monospace, 'Cascadia Code', Consolas, monospace; font-size: .88rem; line-height: 1.55; overflow-wrap: anywhere; }
    .formula-note { margin: .65rem 0 0; color: #61758A; font-size: .86rem; line-height: 1.5; }
    .formula-r { display: flex; flex-wrap: wrap; gap: .5rem; align-items: baseline; margin-top: .6rem; color: #147D8B; font-size: .85rem; }
    .formula-r span { font-weight: 800; }
    .formula-r code { color: #36566D; overflow-wrap: anywhere; }
    .formula-intro { padding: .9rem 1rem; border-left: 4px solid #C2843C; border-radius: 8px; background: #FBF5EC; color: #5D4B35; line-height: 1.55; }
    .beta-hero { position: relative; display: flex; align-items: center; justify-content: space-between; gap: clamp(1rem, 3vw, 2.2rem); margin: .2rem 0 1.25rem; padding: clamp(1.35rem, 3vw, 2.2rem); border-radius: 18px; color: #fff; background: radial-gradient(circle at 86% 15%, rgba(84,195,192,.38), transparent 26%), linear-gradient(112deg, #102A43 0%, #14546B 58%, #168A8B 100%); box-shadow: 0 12px 28px rgba(16,42,67,.17); overflow: hidden; }
    .hero-copy { position: relative; z-index: 1; flex: 1 1 auto; }
    .hero-kicker { display: inline-flex; align-items: center; gap: .5rem; margin-bottom: .65rem; color: #A7E6DF; font-size: .72rem; font-weight: 800; letter-spacing: .14em; text-transform: uppercase; }
    .hero-kicker::before { content: ''; width: 7px; height: 7px; border-radius: 50%; background: #71E0C8; box-shadow: 0 0 0 4px rgba(113,224,200,.15); }
    .hero-copy h2 { margin: 0 0 .55rem; color: #fff; font-size: clamp(1.55rem, 3vw, 2.2rem); font-weight: 780; letter-spacing: -.035em; }
    .hero-copy p { max-width: 670px; margin: 0; color: #E0EDF3; font-size: 1rem; line-height: 1.55; }
    .hero-tags { display: flex; flex-wrap: wrap; gap: .5rem; margin-top: 1.1rem; }
    .hero-tag { padding: .38rem .68rem; border: 1px solid rgba(255,255,255,.20); border-radius: 999px; background: rgba(255,255,255,.09); color: #E9F6F6; font-size: .72rem; font-weight: 680; letter-spacing: .025em; }
    .hero-visual { position: relative; z-index: 1; flex: 0 0 clamp(235px, 31%, 345px); padding: .85rem 1rem .65rem; border: 1px solid rgba(255,255,255,.21); border-radius: 15px; background: rgba(10,34,51,.24); box-shadow: inset 0 1px 0 rgba(255,255,255,.09); backdrop-filter: blur(5px); }
    .hero-visual-head { display: flex; align-items: center; justify-content: space-between; color: #E8F4F5; font-size: .72rem; font-weight: 720; letter-spacing: .035em; }
    .hero-visual-status { display: inline-flex; align-items: center; gap: .38rem; color: #AFE9DC; font-size: .61rem; font-weight: 800; letter-spacing: .1em; }
    .hero-visual-status::before { content: ''; width: 6px; height: 6px; border-radius: 50%; background: #71E0C8; }
    .hero-svg { display: block; width: 100%; height: auto; margin-top: .45rem; overflow: visible; }
    .hero-visual-foot { display: flex; justify-content: space-between; padding: 0 .2rem; color: #C7DDE5; font-size: .62rem; font-weight: 650; letter-spacing: .08em; text-transform: uppercase; }
    @keyframes beta-pulse { 0%, 100% { opacity: .72; } 50% { opacity: 1; } }
    .hero-pulse { animation: beta-pulse 2.8s ease-in-out infinite; }
    .btn { border-radius: 9px; font-weight: 650; transition: transform .15s ease, box-shadow .15s ease; }
    .btn-primary { background: linear-gradient(100deg, #147D8B, #209A94); border: 0; box-shadow: 0 4px 12px rgba(20,125,139,.18); }
    .btn-primary:hover { background: linear-gradient(100deg, #116A78, #168884); transform: translateY(-1px); }
    .btn-outline-primary { color: #147D8B; border-color: #77BABC; background: #F8FCFC; }
    .btn-outline-primary:hover { color: #fff; background: #147D8B; border-color: #147D8B; }
    .table thead th { color: #526A80; font-size: .8rem; letter-spacing: .035em; text-transform: uppercase; border-bottom-color: #DCE6ED; }
    .table-responsive { max-width: 100%; overflow-x: auto; }
    .shiny-plot-output { display: block; width: 100% !important; min-width: 1px; max-width: 100%; min-height: 280px; }
    .shiny-plot-output img { display: block; width: 100% !important; max-width: 100%; height: auto; }
    .card, .card-body, .bslib-card, .content-grid > *, .compare-grid > * { min-width: 0; max-width: 100%; }
    .table-responsive table { min-width: 560px; }
    #tabla_resumen, #tabla_comparacion { display: block; max-width: 100%; overflow-x: auto; -webkit-overflow-scrolling: touch; }
    #tabla_resumen table, #tabla_comparacion table { min-width: 650px; }
    pre { max-height: 70vh; overflow: auto; padding: 1rem 1.15rem; border: 1px solid #24445B; border-radius: 12px; background: #102A43; color: #E8F2F6; font-size: .86rem; line-height: 1.55; }
    .shiny-output-error { color: #A53943; }
    @media (max-width: 1100px) { .kpi-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); } .compare-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); } }
    @media (max-width: 760px) { .content-grid, .kpi-grid, .compare-grid, .formula-grid { grid-template-columns: minmax(0, 1fr); } .beta-hero { align-items: stretch; flex-direction: column; } .hero-visual { flex-basis: auto; width: 100%; max-width: 390px; } .nav-tabs { flex-wrap: nowrap; overflow-x: auto; } .nav-tabs .nav-link { white-space: nowrap; } .bslib-sidebar-layout > .main { padding: .75rem .65rem 1.5rem; } .navbar .navbar-brand, .bslib-page-title { max-width: calc(100vw - 65px); white-space: normal !important; overflow-wrap: anywhere; font-size: .95rem; line-height: 1.2; } .navbar .navbar-brand::before { flex: 0 0 34px; } .shiny-plot-output { height: 500px !important; min-height: 500px; } .card-body { padding: .8rem; } .shiny-plot-output img { height: 100% !important; object-fit: contain; } }
    .explore-hero { padding: clamp(1.2rem, 3vw, 2rem); margin-bottom: 1rem; color: white; border-radius: 18px; background: radial-gradient(circle at 85% 15%, #2BAAA2 0, transparent 35%), linear-gradient(115deg, #102A43, #145E71); }
    .explore-hero h2 { color: white; font-weight: 780; margin: .4rem 0; font-size: clamp(1.4rem, 3vw, 2.1rem); }
    .explore-hero p { color: #E0F2F2; margin: 0; max-width: 650px; }
    .explore-kicker { font-size: .7rem; font-weight: 800; letter-spacing: .12em; color: #A7E6DF; }
    .explore-layout { display: grid; grid-template-columns: minmax(260px, 340px) minmax(0, 1fr); gap: 1rem; align-items: stretch; }
    .explore-layout > *, .explore-bottom > * { min-width: 0; }
    .explore-presets, .explore-actions { display: flex; gap: .45rem; flex-wrap: wrap; margin: .7rem 0; }
    .explore-presets .btn { background: #E8F5F3; color: #116A78; border: 1px solid #BBDDD9; }
    .explore-actions .btn { flex: 1 1 135px; }
    .explore-bottom { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 1rem; margin-top: 1rem; }
    .explore-number { color: #147D8B; font-size: clamp(2rem, 5vw, 2.8rem); font-weight: 800; line-height: 1.2; }
    .explore-insight { border-left: 4px solid #2BAAA2; background: #EAF6F4; padding: .7rem; border-radius: 7px; }
    .reto-exito, .reto-pendiente { padding: .8rem; border-radius: 9px; font-weight: 700; }
    .reto-exito { background: #DFF5E9; color: #186743; } .reto-pendiente { background: #FFF3DF; color: #745020; }
    @media (max-width: 760px) { .explore-layout, .explore-bottom { grid-template-columns: minmax(0, 1fr); } .explore-chart { order: -1; } .explore-hero { margin-top: .2rem; } }    .game-result { margin-top: 1rem; }
    .game-score { font-size: clamp(2rem, 6vw, 3rem); font-weight: 800; color: #147D8B; line-height: 1.2; }
    .game-hint { margin: .5rem 0; color: #37566A; }    @media (prefers-reduced-motion: reduce) { .hero-pulse, .btn { animation: none !important; transition: none !important; } }
  "))),
  navset_card_tab(
    id = "pestanas",
    nav_panel(
      "Aprender jugando",
      div(class = "explore-hero",
          span(class = "explore-kicker", "RETO VISUAL"),
          h2("Iguala la curva misteriosa"),
          p("La linea violeta es el objetivo. Ajusta tu curva verde y observa como sube tu puntuacion.")),
      div(class = "explore-layout",
          card(class = "explore-controls", card_header("Tu intento"), card_body(
            sliderInput("juego_a", "Forma a", min = .5, max = 10, value = 4, step = .1),
            sliderInput("juego_b", "Forma b", min = .5, max = 10, value = 4, step = .1),
            actionButton("juego_nuevo", "Nueva curva", class = "btn-primary"),
            p(class = "small text-secondary mt-3", "Consejo: a desplaza el centro hacia 1; b lo desplaza hacia 0.")
          )),
          card(class = "explore-chart", card_header("Compara las dos curvas"),
               card_body(plotOutput("juego_grafico", height = "430px")))
      ),
      card(class = "game-result", card_header("Tu puntuacion y pista"), card_body(uiOutput("juego_resultado")))
    ),    nav_panel(
      "Explorador",
      div(class = "explore-hero",
          div(span(class = "explore-kicker", "LABORATORIO INTERACTIVO"),
              h2("Descubra la forma de cada distribucion"),
              p("Mueva los controles y observe como cambia la curva. Guarde una forma para compararla con otra."))),
      div(class = "explore-layout",
          card(class = "explore-controls", card_header("Diseñe la curva"), card_body(
            sliderInput("explorar_alpha", "Forma a", min = 0.2, max = 12, value = 4, step = 0.1),
            sliderInput("explorar_beta", "Forma b", min = 0.2, max = 12, value = 2, step = 0.1),
            sliderInput("explorar_umbral", "Limite del area sombreada", min = 0.05, max = 0.95, value = 0.7, step = 0.01),
            div(class = "explore-presets",
                actionButton("forma_equilibrada", "Simetrica"), actionButton("forma_izquierda", "Hacia 0"),
                actionButton("forma_derecha", "Hacia 1"), actionButton("forma_extremos", "En extremos")),
            div(class = "explore-actions", actionButton("guardar_escenario", "Guardar curva", class = "btn-primary"),
                actionButton("borrar_escenario", "Quitar comparacion"))
          )),
          card(class = "explore-chart", card_header("Curva en tiempo real"), card_body(
            plotOutput("explorar_grafico", height = "430px")
          ))
      ),
      div(class = "explore-bottom",
          card(card_header("Que muestra la curva"), card_body(uiOutput("explorar_lectura"))),
          card(card_header("Reto interactivo"), card_body(
            selectInput("reto_forma", "Elija un reto", choices = c(
              "Crear una curva simetrica" = "simetrica",
              "Concentrar valores hacia 1" = "derecha",
              "Crear dos picos en los extremos" = "extremos")),
            uiOutput("explorar_reto")
          ))
      )
    ),    nav_panel(
      "Inicio",
      div(class = "beta-hero",
          div(class = "hero-copy",
              span(class = "hero-kicker", "Probabilidad continua · Tema 11"),
              h2("Explora la distribución Beta"),
              p("Calcula, visualiza y ajusta proporciones con un flujo claro y resultados listos para interpretar."),
              div(class = "hero-tags", span(class = "hero-tag", "Probabilidad exacta"),
                  span(class = "hero-tag", "Simulación"), span(class = "hero-tag", "Ajuste MLE"))),
          div(class = "hero-visual",
              div(class = "hero-visual-head", span("Forma de la densidad"),
                  span(class = "hero-visual-status", "MODELO BETA")),
              tags$svg(
                class = "hero-svg", viewBox = "0 0 320 140", role = "img",
                `aria-label` = "Ilustración de una curva de densidad Beta en el intervalo de cero a uno",
                tags$line(x1 = "16", y1 = "119", x2 = "304", y2 = "119", stroke = "rgba(229,243,247,.42)", `stroke-width` = "1"),
                tags$line(x1 = "16", y1 = "20", x2 = "16", y2 = "119", stroke = "rgba(229,243,247,.24)", `stroke-width` = "1"),
                tags$path(d = "M16 112 C54 105 74 54 112 35 C150 15 181 25 211 48 C245 74 270 103 304 112 L304 119 L16 119 Z",
                          fill = "rgba(113,224,200,.20)"),
                tags$path(d = "M16 112 C54 105 74 54 112 35 C150 15 181 25 211 48 C245 74 270 103 304 112",
                          fill = "none", stroke = "#8DE8D4", `stroke-width` = "3.5", `stroke-linecap` = "round"),
                tags$line(x1 = "142", y1 = "22", x2 = "142", y2 = "119", stroke = "rgba(255,255,255,.54)", `stroke-width` = "1.2", `stroke-dasharray` = "4 5"),
                tags$circle(cx = "142", cy = "25", r = "5", fill = "#F6C779", class = "hero-pulse")
              ),
              div(class = "hero-visual-foot", span("0"), span("densidad f(x)"), span("1"))
          )
      ),
      div(class = "page-grid content-grid",
        card(card_header("¿Qué estudia esta aplicación?"), card_body(
          p("La distribución Beta modela cantidades continuas entre 0 y 1, como proporciones, tasas, probabilidades y fracciones."),
          p("Sus parámetros α y β controlan la forma. La aplicación calcula probabilidades, cuantiles, momentos, gráficos, simulaciones y ajustes a datos."),
          tags$div(class = "formula", tags$b("Densidad"), "  f(x) = x^(α−1)(1−x)^(β−1) / B(α, β),   0 < x < 1")
        )),
        card(card_header("Cómo empezar"), card_body(
          tags$ol(
            tags$li("Cambie α y β en el panel izquierdo."),
            tags$li("Seleccione una probabilidad o percentil."),
            tags$li("Revise el área sombreada y los resultados en Calculadora."),
            tags$li("Siga el Ejercicio guiado y descargue el código para repetirlo en R.")
          ),
          p(class = "text-secondary", "Los cálculos de probabilidad usan las funciones de distribución de R y respetan los límites del soporte.")
        ))
      ),
      card(card_header("Guía rápida de la forma"), card_body(tableOutput("tabla_forma")))
    ),
    nav_panel(
      "Calculadora",
      div(class = "page-grid kpi-grid",
        card(class = "metric-card metric-teal",
             card_header(tags$span(class = "metric-heading", tags$span(class = "metric-symbol", "μ"), "Esperanza E(X)")),
             card_body(div(class = "metric", textOutput("media_txt")), textOutput("media_formula"))),
        card(class = "metric-card metric-blue",
             card_header(tags$span(class = "metric-heading", tags$span(class = "metric-symbol", "σ²"), "Varianza Var(X)")),
             card_body(div(class = "metric", textOutput("varianza_txt")), textOutput("sd_txt"))),
        card(class = "metric-card metric-green",
             card_header(tags$span(class = "metric-heading", tags$span(class = "metric-symbol", "P"), "Probabilidad elegida")),
             card_body(div(class = "metric", textOutput("prob_txt")), textOutput("prob_label"))),
        card(class = "metric-card metric-amber",
             card_header(tags$span(class = "metric-heading", tags$span(class = "metric-symbol", "q"), "Percentil c")),
             card_body(div(class = "metric", textOutput("cuantil_txt")), textOutput("cuantil_label")))
      ),
      card(card_header("Densidad y región de probabilidad"), card_body(
        plotOutput("grafico_beta", height = "440px"),
        downloadButton("descargar_grafico", "Descargar gráfico PNG", class = "btn-outline-primary")
      )),
      div(class = "page-grid content-grid",
        card(card_header("Resumen estadístico"), card_body(tableOutput("tabla_resumen"))),
        card(card_header("Interpretación"), card_body(uiOutput("interpretacion")))
      ),
      card(card_body(downloadButton("descargar_resumen", "Descargar resumen CSV", class = "btn-outline-primary"))),
      card(card_header("Cálculo paso a paso"), card_body(uiOutput("pasos_calculo")))
    ),
    nav_panel(
      "Comparar escenarios",
      p(class = "text-secondary", "Compare cómo cambian la forma, la media y la probabilidad al modificar los parámetros Beta."),
      div(class = "page-grid compare-grid",
        card(class = "metric-card metric-teal", card_header("A · Parámetros actuales"), card_body(textOutput("comp_a_text"))),
        card(card_header("B · Escenario alternativo"), card_body(
          numericInput("comp_alpha_b", HTML("Parámetro α de B"), value = 2, min = 0.000001, step = 0.25),
          numericInput("comp_beta_b", HTML("Parámetro β de B"), value = 5, min = 0.000001, step = 0.25)
        )),
        card(card_header("C · Tercer escenario"), card_body(
          numericInput("comp_alpha_c", HTML("Parámetro α de C"), value = 1, min = 0.000001, step = 0.25),
          numericInput("comp_beta_c", HTML("Parámetro β de C"), value = 1, min = 0.000001, step = 0.25)
        ))
      ),
      card(card_header("Curvas superpuestas"), card_body(
        plotOutput("grafico_comparacion", height = "430px"),
        p(class = "text-secondary small mb-0", "Las líneas discontinuas marcan las esperanzas. La tabla usa la probabilidad seleccionada en el panel lateral.")
      )),
      card(card_header("Resumen comparativo"), card_body(
        p(textOutput("comp_prob_label")),
        tableOutput("tabla_comparacion"),
        downloadButton("descargar_comparacion", "Descargar comparación CSV", class = "btn-outline-primary")
      ))
    ),
    nav_panel(
      "Ejercicio guiado",
      div(class = "page-grid content-grid",
        card(card_header("Enunciado"), card_body(
          p(HTML("Sea <b>X ~ Beta(4, 2)</b>. Calcule la esperanza, la varianza, la moda y la probabilidad <b>P(0.2 ≤ X ≤ 0.7)</b>. Interprete el resultado y verifíquelo con R.")),
          p("Este ejemplo queda cargado al pulsar el botón del panel izquierdo.")
        )),
        card(card_header("Resolución matemática"), card_body(uiOutput("solucion_ejercicio")))
      ),
      card(card_header("Qué significa el resultado"), card_body(
        p(HTML("El área bajo la curva entre 0.2 y 0.7 es aproximadamente <b>0.5215</b>, es decir, <b>52.15%</b>. La media indica el centro de balance, no necesariamente el punto más frecuente; la moda está en 0.75.")),
        p("Para parámetros generales, la integral se expresa mediante la beta incompleta regularizada. R la calcula con pbeta(). Para Beta(4,2), la integral también se simplifica a una expresión polinómica.")
      ))
    ),
    nav_panel(
      "Simulación",
      div(class = "page-grid content-grid",
        card(card_header("Diseño de la simulación"), card_body(
          numericInput("n_sim", "Tamaño de la muestra", value = 2000, min = 50, max = 200000, step = 100),
          numericInput("semilla", "Semilla aleatoria", value = 2026, min = 0, max = 2147483647, step = 1),
          actionButton("simular", "Generar muestra", class = "btn-primary"),
          br(), br(),
          downloadButton("descargar_muestra", "Descargar muestra CSV", class = "btn-outline-primary"),
          p(class = "text-secondary small mt-2", "La semilla permite reproducir la misma muestra. Pulse Generar muestra otra vez después de cambiar los parámetros, el tamaño o la semilla.")
        )),
        card(card_header("Resumen de la muestra"), card_body(tableOutput("tabla_sim")))
      ),
      div(class = "page-grid content-grid",
        card(card_header("Histograma y densidad teórica"), card_body(plotOutput("grafico_sim", height = "350px"))),
        card(card_header("Distribución acumulada"), card_body(plotOutput("grafico_ecdf", height = "350px")))
      )
    ),
    nav_panel(
      "Ajuste a datos",
      div(class = "page-grid content-grid",
        card(card_header("Importar observaciones"), card_body(
          p("Escriba o pegue valores directamente, o use un archivo CSV."),
          textAreaInput(
            "datos_teclado", "Datos por teclado (opcional)", value = "", rows = 5,
            placeholder = "0.12, 0.35, 0.48, 0.62, 0.74\n0.83, 0.55, 0.41"
          ),
          p(class = "text-secondary small", "Separadores: coma, punto y coma, espacios o líneas nuevas. Con coma decimal, separe con punto y coma: 0,12; 0,35; 0,74."),
          p(class = "text-secondary small", "Si el campo manual tiene datos, se usa ese contenido; si está vacío, se usa el CSV."),
          hr(),
          p("O seleccione un archivo CSV y una columna numérica:"),
          fileInput("archivo_csv", "Archivo CSV", accept = c(".csv", "text/csv")),
          uiOutput("selector_columna"),
          p(class = "text-secondary small", "Se necesitan al menos 3 valores estrictamente entre 0 y 1. Los NA e infinitos del CSV se excluyen y se informan.")
        )),
        card(card_header("Estimación por máxima verosimilitud"), card_body(
          uiOutput("mensaje_ajuste"), tableOutput("tabla_ajuste"),
          p(class = "text-secondary small", "Los IC 95% de α y β son aproximaciones de Wald en escala logarítmica; con muestras pequeñas deben leerse con cautela."),
          p(class = "text-secondary small", "AIC y BIC ayudan a comparar modelos sobre los mismos datos. No se muestra un p-valor KS porque los valores críticos usuales no valen si los parámetros se estiman con la misma muestra.")
        ))
      ),
      card(card_header("Datos y distribución ajustada"), card_body(plotOutput("grafico_ajuste", height = "390px")))
    ),
    nav_panel(
      "Fórmulas",
      p(class = "text-secondary", "Referencia de las fórmulas principales de la distribución Beta, las probabilidades, sus medidas descriptivas y el ajuste estadístico."),
      div(class = "formula-intro",
          tags$b("Notación: "), "X ~ Beta(α, β), α > 0, β > 0 y s = α + β. ψ es la función digamma, ψ₁ la trigamma y (a)ᵣ = a(a+1)…(a+r−1) es el factorial ascendente."),
      card(card_header("1 · Definición, densidad y probabilidades"), card_body(
        div(class = "formula-grid",
          tarjeta_formula("Función beta", "B(α, β) = ∫₀¹ t^(α−1)(1−t)^(β−1) dt = Γ(α)Γ(β) / Γ(α+β)", "Es la constante de normalización: el área total bajo la densidad es 1.", "beta(α, β)  |  lbeta(α, β)"),
          tarjeta_formula("Simetría y recurrencia de B", "B(α, β) = B(β, α);  B(α+1, β) = α/(α+β)·B(α, β);  B(α, β+1) = β/(α+β)·B(α, β)", "Estas identidades permiten simplificar constantes beta y momentos.", "beta(α, β)"),
          tarjeta_formula("Densidad Beta estándar", "f(x) = x^(α−1)(1−x)^(β−1) / B(α, β),  0 < x < 1", "Fuera del intervalo [0,1], la densidad es cero. En los extremos puede crecer sin límite si algún parámetro es menor que 1.", "dbeta(x, shape1 = α, shape2 = β)"),
          tarjeta_formula("Beta incompleta y acumulada", "Bₓ(α, β) = ∫₀ˣ t^(α−1)(1−t)^(β−1) dt;  Iₓ(α, β) = Bₓ(α, β) / B(α, β)", "La función acumulada es F(x) = P(X ≤ x) = Iₓ(α, β).", "pbeta(x, α, β)"),
          tarjeta_formula("Cola derecha", "P(X ≥ x) = 1 − Iₓ(α, β) = I₁₋ₓ(β, α)", "La segunda igualdad usa la simetría de la Beta y ayuda a calcular probabilidades de cola.", "pbeta(x, α, β, lower.tail = FALSE)"),
          tarjeta_formula("Probabilidad entre límites", "P(a ≤ X ≤ b) = I_b(α, β) − I_a(α, β),  0 ≤ a ≤ b ≤ 1", "Como X es continua, incluir o excluir los extremos no cambia la probabilidad. La app usa la cola más estable numéricamente.", "pbeta(b, α, β) − pbeta(a, α, β)"),
          tarjeta_formula("Cuantil o percentil", "qₚ = F⁻¹(p),  tal que  P(X ≤ qₚ) = p,  0 ≤ p ≤ 1", "En general, el cuantil se obtiene numéricamente, no mediante una fórmula elemental cerrada.", "qbeta(p, α, β)"),
          tarjeta_formula("Densidad en el intervalo [L, U]", "fₓ(x) = (x−L)^(α−1)(U−x)^(β−1) / [(U−L)^(α+β−1) B(α, β)]", "Es la transformación X = L + (U−L)Y, con Y ~ Beta(α, β) y L < x < U.", "y <- (x - L) / (U - L);  dbeta(y, α, β) / (U - L)"),
          tarjeta_formula("Simulación", "X₁, …, Xₙ independientes con distribución Beta(α, β)", "Sirve para estudiar el comportamiento del modelo y aproximar cantidades mediante una muestra aleatoria.", "rbeta(n, shape1 = α, shape2 = β)")
        )
      )),
      card(card_header("2 · Momentos y forma de la distribución"), card_body(
        div(class = "formula-grid",
          tarjeta_formula("Momento de orden r", "E(Xʳ) = B(α+r, β) / B(α, β) = (α)ᵣ / (α+β)ᵣ", "Para r entero no negativo; r = 1 da la media y r = 2 permite obtener el segundo momento.", "beta(α + r, β) / beta(α, β)"),
          tarjeta_formula("Esperanza", "E(X) = μ = α / (α + β)", "Es el centro de balance de la distribución.", "α / (α + β)"),
          tarjeta_formula("Varianza y desviación estándar", "Var(X) = αβ / [(α+β)²(α+β+1)];  σ = √Var(X)", "La varianza mide dispersión alrededor de la media.", "α * β / ((α + β)^2 * (α + β + 1))"),
          tarjeta_formula("Coeficiente de variación", "CV = σ / μ = √{β / [α(α+β+1)]}", "Es una medida de dispersión relativa; aquí se expresa como proporción de la media.", "sd(X) / mean(X)"),
          tarjeta_formula("Moda y casos de borde", "m = (α−1) / (α+β−2),  si α > 1 y β > 1", "Si α = β = 1, todos los puntos son modales. Si α ≤ 1 ≤ β y no son ambos 1, la moda está en 0; si β ≤ 1 ≤ α y no son ambos 1, está en 1. Si α < 1 y β < 1, ambos extremos son modales y la densidad crece sin límite en ellos.", "(α - 1) / (α + β - 2), cuando α, β > 1"),
          tarjeta_formula("Asimetría de Fisher", "γ₁ = 2(β−α)√(α+β+1) / [(α+β+2)√(αβ)]", "El signo indica hacia qué lado se extiende más la cola.", "La app la calcula en el resumen estadístico."),
          tarjeta_formula("Exceso de curtosis", "γ₂ = 6{(α−β)²(α+β+1) − αβ(α+β+2)} / [αβ(α+β+2)(α+β+3)]", "Es la curtosis menos 3; para la distribución normal el exceso es cero.", "La app informa el exceso de curtosis."),
          tarjeta_formula("Entropía diferencial", "h(X) = log B(α,β) − (α−1)ψ(α) − (β−1)ψ(β) + (α+β−2)ψ(α+β)", "Mide la incertidumbre diferencial de una variable continua. ψ es la función digamma.", "lbeta(α, β) y digamma()"),
          tarjeta_formula("Simetría", "Si X ~ Beta(α, β), entonces 1−X ~ Beta(β, α)", "La distribución es simétrica alrededor de 1/2 cuando α = β.", "rbeta(n, β, α) tiene la misma ley que 1 - rbeta(n, α, β)")
        )
      )),
      card(card_header("3 · Estimación de parámetros con datos"), card_body(
        div(class = "formula-grid",
          tarjeta_formula("Método de momentos", "κ = x̄(1−x̄) / s² − 1;  α̂ = x̄κ;  β̂ = (1−x̄)κ", "Aquí s² es la varianza muestral. Las estimaciones requieren 0 < x̄ < 1 y κ > 0.", "mean(x);  var(x)"),
          tarjeta_formula("Log-verosimilitud", "ℓ(α,β) = n[log Γ(α+β)−log Γ(α)−log Γ(β)] + (α−1)Σlog xᵢ + (β−1)Σlog(1−xᵢ)", "Se usa cuando las observaciones independientes están estrictamente dentro de (0,1). El ajuste de la app maximiza esta función.", "lbeta(α, β) + sum((α-1)*log(x) + (β-1)*log1p(-x))"),
          tarjeta_formula("Ecuaciones de máxima verosimilitud", "n[ψ(α+β)−ψ(α)] + Σlog xᵢ = 0;  n[ψ(α+β)−ψ(β)] + Σlog(1−xᵢ) = 0", "ψ es la función digamma. No tienen una solución explícita general y se resuelven numéricamente.", "digamma()  |  optim()"),
          tarjeta_formula("Información de Fisher", "I = n [[ψ₁(α)−ψ₁(s), −ψ₁(s)]; [−ψ₁(s), ψ₁(β)−ψ₁(s)]],  s = α+β", "La matriz de covarianza aproximada de los estimadores es I⁻¹. ψ₁ es la función trigamma.", "trigamma()"),
          tarjeta_formula("IC aproximado del 95%", "IC(α) ≈ exp[log(α̂) ± 1.96·SE(α̂)/α̂];  IC(β) ≈ exp[log(β̂) ± 1.96·SE(β̂)/β̂]", "Aproximación de Wald en escala logarítmica para mantener extremos positivos; con muestras pequeñas puede ser imprecisa.", "Se informa en la tabla de ajuste a datos."),
          tarjeta_formula("Criterios AIC y BIC", "AIC = 2k − 2ℓ̂;  BIC = k log(n) − 2ℓ̂;  k = 2 para Beta", "Sirven para comparar modelos ajustados a los mismos datos. Valores menores indican mejor equilibrio entre ajuste y complejidad.", "AIC(modelo)  |  BIC(modelo)")
        )
      )),
      card(card_header("4 · Extensión relacionada: modelo Beta-Binomial"), card_body(
        div(class = "formula-grid",
          tarjeta_formula("Actualización conjugada", "p ~ Beta(α, β);  K|p ~ Binomial(n,p)  ⇒  p|K=k ~ Beta(α+k, β+n−k)", "Se usa en estadística Bayesiana cuando una probabilidad desconocida tiene una prior Beta y se observan éxitos y fracasos.", "La posterior actualiza α con éxitos y β con fracasos."),
          tarjeta_formula("Probabilidad predictiva", "P(K=k) = C(n,k) B(α+k, β+n−k) / B(α, β),  k = 0,…,n", "Es la distribución marginal Beta-Binomial asociada con el modelo conjugado.", "choose(n, k) * beta(α + k, β + n - k) / beta(α, β)")
        )
      )),
      card(card_header("Funciones de R relacionadas"), card_body(
        div(class = "formula-grid",
          tarjeta_formula("Densidad, acumulada, cuantiles y aleatorios", "dbeta · pbeta · qbeta · rbeta", "Las cuatro funciones principales de la distribución Beta en R base (paquete stats).", "?Beta"),
          tarjeta_formula("Funciones especiales y ajuste", "beta · lbeta · digamma · trigamma · optim", "Constante beta, logaritmo de B, derivadas de log Γ y optimización numérica.", "stats::dbeta(), stats::pbeta(), stats::qbeta(), stats::rbeta()")
        )
      )),
      p(class = "text-secondary small", "Las expresiones de estimación describen el modelo Beta estándar. La app restringe el ajuste a datos estrictamente entre 0 y 1 y presenta los intervalos MLE como aproximaciones asintóticas.")
    ),
    nav_panel(
      "Código explicado",
      card(card_header("Código R para los valores actuales"), card_body(
        p("El archivo descargable reproduce las fórmulas, valida el intervalo, calcula la probabilidad y el percentil, grafica el área y genera una simulación."),
        downloadButton("descargar_codigo", "Descargar script R", class = "btn-primary"),
        br(), br(), verbatimTextOutput("codigo_texto", placeholder = TRUE)
      )),
      card(card_header("Cómo ejecutar el programa"), card_body(
        tags$ol(
          tags$li(HTML("En RStudio, abra <code>app.R</code> y pulse <b>Run App</b>.")),
          tags$li(HTML("Si es la primera vez, instale los paquetes escribiendo en la consola: <code>install.packages(c('shiny', 'bslib', 'ggplot2'))</code>.")),
          tags$li(HTML("Para ejecutar desde la consola, use <code>shiny::runApp('ruta/a/outputs')</code>.")),
          tags$li("Use Calculadora para el análisis y Ejercicio guiado para seguir una resolución completa.")
        )
      ))
    )
  )
)




shinyApp(ui = ui, server = server)
