### Gheatmap FUCK AROUND AND FIND OUT ####
p <- eukpsbp
data <- psbp.aln.clean.euk
offset = 0
width = 1
low = "green"
high = "red"
color = "white"
colnames = TRUE
colnames_position = "bottom"
colnames_angle = 0
colnames_level = NULL
colnames_offset_x = 0
colnames_offset_y = 0
font.size = 4
family = ""
hjust = 0.5
legend_title = "value"
custom_column_labels = NULL
  GHEAT <- function (p, data, offset = 0, width = 1, low = "green", high = "red", 
          color = "white", colnames = TRUE, colnames_position = "bottom", 
          colnames_angle = 0, colnames_level = NULL, colnames_offset_x = 0, 
          colnames_offset_y = 0, font.size = 4, family = "", hjust = 0.5, 
          legend_title = "value", custom_column_labels = NULL) {
  colnames_position %<>% match.arg(c("bottom", "top"))
  variable <- value <- lab <- y <- NULL
  width <- width * (p$data$x %>% range(na.rm = TRUE) %>% diff)/ncol(data)
  isTip <- x <- from <- to <- custom_labels <- NULL
  df <- p$data
  
  
  nodeCo <- intersect(df %>% dplyr::filter(is.na(x)) %>% select(parent, 
                                                                node) %>% unlist(), df %>% dplyr::filter(!is.na(x)) %>% 
                        select(parent, node) %>% unlist())
  labCo <- df %>% dplyr::filter(node %in% nodeCo) %>% 
    select(.data$label) %>% unlist()
  selCo <- intersect(labCo, rownames(data))
  isSel <- df$label %in% selCo
  df <- df[df$isTip | isSel, ]
  start <- max(df$x, na.rm = TRUE) + offset
  dd <- as.data.frame(data)
  i <- order(df$y)
  i <- i[!is.na(df$y[i])]
  lab <- df$label[i]
  dd <- dd[match(lab, rownames(dd)), , drop = FALSE]
  dd$y <- sort(df$y)
  dd$lab <- lab
  dd <- gather(dd, variable, value, -c(lab, y))
  i <- which(dd$value == "")
  if (length(i) > 0) {
    dd$value[i] <- NA
  }
  if (is.null(colnames_level)) {
    dd$variable <- factor(dd$variable, levels = colnames(data))
  } else {
    dd$variable <- factor(dd$variable, levels = colnames_level)
  }
  V2 <- start + as.numeric(dd$variable) * width
  mapping <- data.frame(from = dd$variable, to = V2)
  mapping <- unique(mapping)
  dd$x <- V2
  dd$width <- width
  dd[[".panel"]] <- factor("Tree")
  # if (is.null(color)) {
    p2 <- p + geom_tile(data = dd, aes(x, y, fill = value), 
                        width = width, inherit.aes = FALSE)+
      geom_text(
        data = dd,
        aes(x = x, y = y, label = value),
        inherit.aes = FALSE,
        size = 2.2,
        color = "black",
        angle = colnames_angle
      )
  # } else {
  #   p2 <- p + geom_tile(data = dd, aes(x, y, fill = value), 
  #                       width = width, color = color, inherit.aes = FALSE)
  # }
  # if (is(dd$value, "numeric")) {
  #   p2 <- p2 + scale_fill_gradient(low = low, high = high, 
  #                                  na.value = NA, name = legend_title)
  # } else {
    p2 <- p2 + scale_fill_discrete(na.value = NA, name = legend_title)
  # }
  if (colnames) {
    if (colnames_position == "bottom") {
      y <- 0
    } else {
      y <- max(p$data$y) + 1
    }
    mapping$y <- y
    mapping[[".panel"]] <- factor("Tree")
    # if (!is.null(custom_column_labels)) {
    #   if (is.null(names(custom_column_labels))) {
    #     if (length(custom_column_labels) > nrow(mapping)) {
    #       warning(paste("Input column label vector has more elements than there are columns.", 
    #                     "\n", "Using the first ", nrow(mapping), 
    #                     " elements as labels", sep = ""))
    #       mapping[["custom_labels"]] <- as.character(custom_column_labels[1:nrow(mapping)])
    #     } else if (length(custom_column_labels) < nrow(mapping)) {
    #       warning(paste("Input column label vector has fewer elements than there are columns.", 
    #                     "\n", "Using all available labels, n = ", 
    #                     length(custom_column_labels), sep = ""))
    #       mapping[["custom_labels"]] <- as.character(c(custom_column_labels, 
    #                                                    rep("", nrow(mapping) - length(custom_column_labels))))
    #     } else {
    #       mapping[["custom_labels"]] <- custom_column_labels
    #     }
    #   } else {
    #     if (!is.null(colnames_level)) {
    #       vector_order <- colnames_level
    #     } else {
          vector_order <- as.character(mapping$from)
        # }
        for (elem in custom_column_labels) {
          vector_order[which(vector_order == elem)] = names(which(custom_column_labels == 
                                                                    elem))
        }
        mapping[["custom_labels"]] <- vector_order
      # }
      p2 <- p2 + geom_text(data = mapping, aes(x = to, 
                                               y = y, label = custom_labels), size = font.size, 
                           family = family, inherit.aes = FALSE, angle = 90, 
                           nudge_x = colnames_offset_x, nudge_y = colnames_offset_y, 
                           hjust = hjust)
    # } else {
    #   p2 <- p2 + geom_text(data = mapping, aes(x = to, 
    #                                            y = y, label = from), size = font.size, family = family, 
    #                        inherit.aes = FALSE, angle = colnames_angle, 
    #                        nudge_x = colnames_offset_x, nudge_y = colnames_offset_y, 
    #                        hjust = hjust)
    # }
  # }
  p2 <- p2 + theme(legend.position = "right")
  if (!colnames) {
    p2 <- p2 + scale_y_continuous(expand = c(0, 0))
  }
  # attr(p2, "mapping") <- mapping
p2
  }
  }

GHEAT(eukpsbp, psbp.aln.clean.euk, offset = 3, width =1, font.size = 4, colnames_angle =-90 , hjust = 0,colnames_position= "top", colnames = TRUE, colnames_offset_y = -60)+
  scale_fill_manual( values = c('white',"#ff1122","#ff1166", "#1133bb","#1144ff","#1166ff",
                                "#6e8","#7e8","#8e8","#9e8","#ae8","#be8","#ce8",
                                "#b84","#d84","#f61","#f64","#f84","#fa4","#fa6","#fa8","#000"), name = "Amino Acid", breaks = c("-","D","E","H","K","R","T","C","Y","N","G","S","Q","M","P","W","I","A","V","L","F","X"))

