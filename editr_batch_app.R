# =====================================================================
# EditR batch app
# Written almost entirely by AI (Claude, by Anthropic), building on EditR's
# code. Not formally validated.
# A web page like EditR, but for every .ab1 file in a folder and all of
# its subfolders. Also saves one Excel workbook in each folder.
#
# Put this file next to global.R from https://github.com/MoriarityLab/EditR
# Open it in RStudio and click Run App. Nothing in here needs editing.
#
# If the files in a folder need different spacers, put a guides.csv in that
# folder and list every file. trim5 and trim3 can be left blank:
#
#   file,spacer,revcomp,trim5,trim3
#   sample_A.ab1,CACTGGAATGACACACGCCC,FALSE,,
#   sample_B.ab1,AGCCGGCTGGCTGCAGGCGT,FALSE,20,318
# =====================================================================

# ---- Find and load the EditR functions ------------------------------

find_global <- function() {
  folders <- getwd()
  for (fr in sys.frames()) {            # folder of this script, when Sourced
    if (!is.null(fr$ofile)) folders <- c(dirname(fr$ofile), folders)
  }
  hits <- file.path(folders, "global.R")
  hits <- hits[file.exists(hits)]
  if (length(hits) == 0) {
    stop("Can't find global.R. Put this file in the EditR folder, then click Run App.",
         call. = FALSE)
  }
  hits[1]
}

global_file <- find_global()

needed <- c("shiny", "Biostrings", "sangerseqR", "gamlss", "magrittr", "dplyr",
            "tidyr", "ggplot2", "cowplot", "gridExtra", "rmarkdown", "plotly",
            "yaml", "openxlsx")
absent <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(absent) > 0) {
  stop("These packages need installing first: ", paste(absent, collapse = ", "),
       call. = FALSE)
}

suppressPackageStartupMessages(source(global_file))


# ---- Input checks ---------------------------------------------------

clean_spacer <- function(x) {
  x <- gsub("U", "T", toupper(gsub("[[:space:]]", "", as.character(x))))
  if (length(x) != 1 || is.na(x) || x == "") stop("No spacer sequence given")
  if (grepl("[^ACGT]", x)) stop("Spacer contains letters other than A, C, G, T: ", x)
  x
}

parse_flag <- function(x) {
  x <- tolower(trimws(as.character(x)))
  if (is.na(x) || x %in% c("", "false", "f", "no", "0")) return(FALSE)
  if (x %in% c("true", "t", "yes", "1")) return(TRUE)
  stop("revcomp should be TRUE or FALSE, not: ", x)
}

parse_trim <- function(x) {
  x <- trimws(as.character(x))
  if (is.na(x) || x == "") return(NA_integer_)
  n <- suppressWarnings(as.integer(x))
  if (is.na(n) || n < 1) stop("trim5 and trim3 should be positive whole numbers, not: ", x)
  n
}

read_guides <- function(folder) {
  path <- file.path(folder, "guides.csv")
  if (!file.exists(path)) return(NULL)
  g <- read.csv(path, colClasses = "character", fileEncoding = "UTF-8-BOM",
                strip.white = TRUE)
  names(g) <- tolower(trimws(names(g)))
  if (!all(c("file", "spacer") %in% names(g))) {
    stop("guides.csv needs at least the columns: file, spacer")
  }
  for (col in c("revcomp", "trim5", "trim3")) {
    if (!col %in% names(g)) g[[col]] <- rep("", nrow(g))
  }
  g <- g[!is.na(g$file) & g$file != "", , drop = FALSE]
  if (anyDuplicated(tolower(g$file))) stop("guides.csv lists the same file twice")
  g
}


# ---- Guide matching -------------------------------------------------
# Same method as GetGuideMatch() in global.R, but that function assumes a
# 20 nt guide when only part of it aligns. This uses the real length, so
# results are identical for 20 nt spacers.

# pairwiseAlignment() moved from Biostrings to pwalign in Bioconductor 3.19
align_pair <- if (requireNamespace("pwalign", quietly = TRUE)) {
  getExportedValue("pwalign", "pairwiseAlignment")
} else {
  getExportedValue("Biostrings", "pairwiseAlignment")
}

match_guide <- function(guide, sangs, sangs.filt) {
  read.seq <- DNAString(paste(sangs.filt$base.call, collapse = ""))
  aln <- align_pair(pattern = guide, subject = read.seq, type = "overlap")
  p.start <- aln@pattern@range@start; p.width <- aln@pattern@range@width
  s.start <- aln@subject@range@start; s.width <- aln@subject@range@width
  if (p.width <= 1) stop("Spacer not found in the read")

  first <- s.start
  last  <- s.start + s.width - 1
  if (s.width != length(guide)) {
    first <- first + (1 - p.start)
    last  <- last + (length(guide) - (p.start + p.width - 1))
  }
  if (first < 1 || last > nrow(sangs.filt)) {
    stop("Spacer not found in the good-quality part of the read")
  }
  coord <- list(start = sangs.filt$index[first], end = sangs.filt$index[last])
  if (coord$end - coord$start + 1 != length(guide)) {
    stop("Spacer only matches with gaps (possible indel or poor-quality read)")
  }
  called <- sangs$base.call[coord$start:coord$end]
  wanted <- strsplit(as.character(guide), "")[[1]]
  coord$mismatches <- sum(called != wanted)
  coord
}


# ---- Analyse one file -----------------------------------------------

BASES <- c("A", "C", "G", "T")
COMPLEMENT <- c(A = "T", C = "G", G = "C", T = "A")

analyse_file <- function(path, spacer, revcomp, trim5, trim3, p_cutoff) {
  guide <- DNAString(spacer)
  if (revcomp) guide <- reverseComplement(guide)
  n <- length(guide)

  # Same steps as server.R
  basecalls <- makeBaseCalls(readsangerseq(path))
  sangs <- CreateSangs(peakAmpMatrix(basecalls), basecalls)

  if (is.na(trim5) && is.na(trim3)) {
    sangs.filt <- sangs[sangs$index > 20, ]
    sangs.filt <- sangs.filt[sangs.filt$Tot.area > mean(sangs.filt$Tot.area) / 10, ]
  } else {
    if (is.na(trim5) || is.na(trim3)) stop("Give both trim5 and trim3, or neither")
    if (trim5 >= trim3) stop("trim5 must be smaller than trim3")
    if (trim3 > nrow(sangs)) stop("trim3 is past the end of the read (", nrow(sangs), " bases)")
    sangs.filt <- sangs[trim5:trim3, ]
  }

  # If the match fails or is poor, see whether the other strand fits better
  other_strand_fits <- function() {
    other <- tryCatch(match_guide(reverseComplement(guide), sangs, sangs.filt),
                      error = function(e) NULL)
    !is.null(other) && other$mismatches <= 0.2 * n
  }
  hint <- paste0(". The other strand matches well: try revcomp = ", !revcomp)

  coord <- tryCatch(match_guide(guide, sangs, sangs.filt), error = function(e) {
    stop(conditionMessage(e), if (other_strand_fits()) hint else "", call. = FALSE)
  })
  # Unrelated sequence can still line up with about 8 of 20 bases different
  wrong.strand <- coord$mismatches > 0.2 * n && other_strand_fits()
  if (wrong.strand || coord$mismatches > 0.35 * n) {
    stop("Spacer not found (best site has ", coord$mismatches, " of ", n,
         " bases different)", if (wrong.strand) hint else "", call. = FALSE)
  }

  # gamlss prints its fitting progress, so hide it
  capture.output(
    nullpar <- suppressMessages(GetNullDistModel(sangs.filt, coord))
  )
  ed <- CreateEditingDF(coord, guide, sangs, nullpar)

  perc <- as.matrix(ed[, paste0(BASES, ".perc")])
  pval <- as.matrix(ed[, paste0(BASES, ".pval")])
  is.guide.base <- outer(ed$guide.seq, BASES, "==")
  sig <- !is.guide.base & !is.na(pval) & pval < p_cutoff

  spacer.pos <- if (revcomp) n + 1 - ed$guide.position else ed$guide.position

  detail <- data.frame(
    "Guide position (as in app)" = ed$guide.position,
    "Spacer position (5'-3')"    = spacer.pos,
    "Guide base"                 = ed$guide.seq,
    "Sanger position"            = ed$index,
    "Sanger base call"           = ed$base.call,
    check.names = FALSE, stringsAsFactors = FALSE)
  for (i in 1:4) detail[[paste(BASES[i], "%")]] <- unname(perc[, i])
  for (i in 1:4) detail[[paste(BASES[i], "p value")]] <- unname(pval[, i])
  detail[["Significant non-guide bases"]] <- apply(sig, 1, function(s) {
    paste(BASES[s], collapse = ", ")
  })

  # Edits written on the spacer strand, e.g. "C6>T 45.2%"
  hits <- which(sig, arr.ind = TRUE)
  hits <- hits[order(spacer.pos[hits[, 1]]), , drop = FALSE]
  edits <- character(0)
  if (nrow(hits) > 0) {
    from <- ed$guide.seq[hits[, 1]]
    to   <- BASES[hits[, 2]]
    if (revcomp) {
      from <- unname(COMPLEMENT[from])
      to   <- unname(COMPLEMENT[to])
    }
    edits <- sprintf("%s%d>%s %.1f%%", from, as.integer(spacer.pos[hits[, 1]]),
                     to, perc[hits])
  }

  # Base information table, as in the app
  baseinfo <- do.call(rbind, lapply(BASES, function(b) {
    par <- nullpar[[tolower(b)]]
    own <- sangs.filt[sangs.filt$base.call == b, ]
    data.frame(
      "Base"                   = b,
      "Average percent signal" = mean(own[[paste0(b, ".perc")]]),
      "Average peak area"      = mean(own[[paste0(b, ".area")]]),
      "Critical percent value" = qZAGA(p = p_cutoff, mu = par$mu, sigma = par$sigma,
                                       nu = par$nu, lower.tail = FALSE),
      "Model mu"               = par$mu,
      "Fillibens correlation"  = par$fillibens,
      check.names = FALSE, stringsAsFactors = FALSE)
  }))

  notes <- character(0)
  if (coord$mismatches > 0.2 * n) {
    notes <- c(notes, paste0(coord$mismatches, " of ", n, " base calls differ from the ",
                             "spacer: heavy editing or a wrong match"))
  }
  low <- baseinfo$Base[is.na(baseinfo[["Fillibens correlation"]]) |
                       baseinfo[["Fillibens correlation"]] < 0.90]
  if (length(low) > 0) {
    notes <- c(notes, paste0("Fillibens correlation below 0.90 for ",
                             paste(low, collapse = ", "), ": noisy read, try trimming"))
  }

  list(detail = detail, sig = sig, baseinfo = baseinfo,
       status = if (length(notes) > 0) "CHECK" else "OK",
       notes = paste(notes, collapse = "; "),
       edits = edits, coord = coord,
       # kept for the plots
       basecalls = basecalls, sangs.filt = sangs.filt, nullpar = nullpar, ed = ed,
       revcomp = revcomp, p_cutoff = p_cutoff)
}


# ---- Write one workbook ---------------------------------------------

add_table <- function(wb, sheet, df, widths) {
  openxlsx::addWorksheet(wb, sheet)
  header <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#D9E2EC",
                                  wrapText = TRUE, valign = "top")
  openxlsx::writeData(wb, sheet, df, headerStyle = header)
  openxlsx::freezePane(wb, sheet, firstRow = TRUE)
  openxlsx::setColWidths(wb, sheet, cols = seq_along(df), widths = widths)
}

number_format <- function(wb, sheet, df, cols, fmt) {
  openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = fmt),
                     rows = seq_len(nrow(df)) + 1, cols = cols,
                     gridExpand = TRUE, stack = TRUE)
}

save_workbook <- function(wb, path) {
  tmp <- tempfile(fileext = ".xlsx")
  on.exit(unlink(tmp))
  openxlsx::saveWorkbook(wb, tmp, overwrite = TRUE)
  if (suppressWarnings(file.copy(tmp, path, overwrite = TRUE))) return(path)
  # Usually means the old workbook is open in Excel
  alt <- sub("\\.xlsx$", format(Sys.time(), "_%Y%m%d-%H%M%S.xlsx"), path)
  if (suppressWarnings(file.copy(tmp, alt))) return(alt)
  stop("Could not save ", path)
}

write_folder <- function(folder, summary, details, sigs, baseinfos) {
  wb <- openxlsx::createWorkbook()

  add_table(wb, "Summary", summary, c(30, 10, 45, 26, 10, 12, 12, 12, 60))
  bad  <- which(summary$Status == "FAILED") + 1
  look <- which(summary$Status == "CHECK") + 1
  if (length(bad) > 0) {
    openxlsx::addStyle(wb, "Summary", openxlsx::createStyle(fgFill = "#F8C9C4"),
                       rows = bad, cols = 2, stack = TRUE)
  }
  if (length(look) > 0) {
    openxlsx::addStyle(wb, "Summary", openxlsx::createStyle(fgFill = "#FCE8B2"),
                       rows = look, cols = 2, stack = TRUE)
  }

  if (length(details) > 0) {
    detail <- do.call(rbind, details)
    sig    <- do.call(rbind, sigs)
    add_table(wb, "Editing", detail, c(30, 10, rep(11, 5), rep(8, 4), rep(11, 4), 16))
    perc.cols <- match(paste(BASES, "%"), names(detail))
    pval.cols <- match(paste(BASES, "p value"), names(detail))
    number_format(wb, "Editing", detail, perc.cols, "0.0")
    number_format(wb, "Editing", detail, pval.cols, "0.00E+00")
    hit <- which(sig, arr.ind = TRUE)
    if (nrow(hit) > 0) {
      openxlsx::addStyle(wb, "Editing", openxlsx::createStyle(fgFill = "#9ACDEE"),
                         rows = hit[, 1] + 1, cols = perc.cols[hit[, 2]], stack = TRUE)
    }

    info <- do.call(rbind, baseinfos)
    add_table(wb, "Base info", info, c(30, 8, rep(14, 5)))
    number_format(wb, "Base info", info, 3:5, "0.0")
    number_format(wb, "Base info", info, 6:7, "0.000")
  }

  # Spacer in the file name, so a run with another spacer makes a new file
  used <- unique(summary$Spacer[nzchar(summary$Spacer)])
  tag <- if (length(used) == 0) "" else if (length(used) == 1) paste0("_", used) else "_multiple_spacers"
  save_workbook(wb, file.path(folder, paste0(basename(folder), tag, "_results.xlsx")))
}


# ---- Analyse one folder ---------------------------------------------

summary_row <- function(file, status, edits = "", used = "", rc = NA, first = NA,
                        last = NA, mismatches = NA, notes = "") {
  data.frame("File" = file, "Status" = status,
             "Significant edits (spacer strand)" = edits,
             "Spacer" = used, "Revcomp" = as.logical(rc),
             "Sanger start" = as.integer(first), "Sanger end" = as.integer(last),
             "Base calls differing from spacer" = as.integer(mismatches),
             "Notes" = notes, check.names = FALSE, stringsAsFactors = FALSE)
}

# tick(file) is called before each file, to move the progress bar
run_folder <- function(folder, files, spacer, revcomp, p_cutoff, save, tick) {
  guides <- read_guides(folder)
  summary <- list()
  results <- list()

  for (f in files) {
    tick(f)
    used <- ""; rc <- NA
    res <- tryCatch({
      if (is.null(guides)) {
        used <- clean_spacer(spacer)
        rc   <- revcomp
        t5   <- NA_integer_
        t3   <- NA_integer_
      } else {
        g <- guides[tolower(guides$file) == tolower(f), , drop = FALSE]
        if (nrow(g) == 0) stop("Not listed in guides.csv")
        used <- clean_spacer(g$spacer)
        rc   <- parse_flag(g$revcomp)
        t5   <- parse_trim(g$trim5)
        t3   <- parse_trim(g$trim3)
      }
      analyse_file(file.path(folder, f), used, rc, t5, t3, p_cutoff)
    }, error = function(e) e)

    if (inherits(res, "error")) {
      summary[[f]] <- summary_row(f, "FAILED", used = used, rc = rc,
                                  notes = conditionMessage(res))
    } else {
      edits <- if (length(res$edits) > 0) paste(res$edits, collapse = ", ") else "none"
      summary[[f]] <- summary_row(f, res$status, edits, used, rc, res$coord$start,
                                  res$coord$end, res$coord$mismatches, res$notes)
      results[[f]] <- res
    }
  }

  # Files named in guides.csv that aren't in the folder (often a typo)
  if (!is.null(guides)) {
    for (f in guides$file[!tolower(guides$file) %in% tolower(files)]) {
      summary[[f]] <- summary_row(f, "FAILED",
                                  notes = "Listed in guides.csv but not in the folder")
    }
  }
  summary <- do.call(rbind, unname(summary))

  saved <- NULL; problem <- NULL
  if (save) {
    details <- lapply(names(results), function(f) {
      cbind(File = f, Status = results[[f]]$status, results[[f]]$detail,
            stringsAsFactors = FALSE)
    })
    infos <- lapply(names(results), function(f) {
      cbind(File = f, results[[f]]$baseinfo, stringsAsFactors = FALSE)
    })
    sigs <- lapply(unname(results), function(r) r$sig)
    saved <- tryCatch(write_folder(folder, summary, details, sigs, infos),
                      error = function(e) {
                        problem <<- paste0("Excel file not saved for ", folder, ": ",
                                           conditionMessage(e))
                        NULL
                      })
  }
  list(summary = summary, results = results, saved = saved, problem = problem)
}


# ---- Plots ----------------------------------------------------------

plot_tiles <- function(res) {
  ed <- res$ed
  long <- do.call(rbind, lapply(BASES, function(b) {
    data.frame(pos = ed$guide.position, base = b,
               perc = ed[[paste0(b, ".perc")]], pval = ed[[paste0(b, ".pval")]],
               own = ed$guide.seq == b, stringsAsFactors = FALSE)
  }))
  long$base <- factor(long$base, levels = rev(BASES))
  long$kind <- ifelse(is.na(long$pval) | long$pval >= res$p_cutoff, "Not significant",
                      ifelse(long$own, "Spacer base", "Possible edit"))
  ggplot(long, aes(x = factor(pos), y = base)) +
    geom_tile(aes(fill = kind), colour = "white") +
    geom_text(aes(label = round(perc)), size = 5) +
    scale_fill_manual(values = c("Spacer base" = "#9acdee", "Possible edit" = "#f7a8a8",
                                 "Not significant" = "#f4f6f8")) +
    scale_x_discrete(position = "top",
                     labels = paste0(ed$guide.seq, "\n", ed$guide.position)) +
    labs(x = NULL, y = NULL, fill = NULL) +
    coord_fixed(1) +
    theme_minimal(base_size = 16) +
    theme(panel.grid = element_blank(), legend.position = "bottom")
}

plot_bars <- function(res) {
  # Reshaped as in server.R, then drawn by EditR's own function
  edit.long <- do.call(rbind, lapply(BASES, function(b) {
    data.frame(guide.position = res$ed$guide.position, guide.seq = res$ed$guide.seq,
               focal.base = b, measure = "perc", value = res$ed[[paste0(b, ".perc")]],
               stringsAsFactors = FALSE)
  }))
  plots <- lapply(BASES, function(b) {
    makeEditingBarPlot(edit.long, res$nullpar[[tolower(b)]], base = b,
                       pval = res$p_cutoff, editing.df = res$ed)
  })
  grid.arrange(grobs = plots, ncol = 2)
}

plot_noise <- function(res) {
  s <- res$sangs.filt
  areas <- as.matrix(s[, paste0(BASES, ".area")])
  signal <- areas[cbind(seq_len(nrow(s)), match(s$base.call, BASES))]
  d <- rbind(data.frame(index = s$index, area = signal, type = "signal"),
             data.frame(index = s$index, area = s$Tot.area - signal, type = "noise"))
  top <- max(d$area, na.rm = TRUE)
  region <- data.frame(index = c(res$coord$start, res$coord$end,
                                 res$coord$end, res$coord$start),
                       area = c(0, 0, top, top))
  p <- ggplot(d, aes(x = index, y = area)) +
    geom_polygon(data = region, fill = "lightgrey") +
    geom_line(aes(colour = type)) +
    scale_colour_manual(values = c(signal = "#5e3c99", noise = "#e66101")) +
    labs(x = "Position in read", y = "Peak area", colour = NULL) +
    theme_minimal(base_size = 13)
  ggplotly(p)
}

# One row per spacer position that holds the "from" base, on the spacer strand
edit_values <- function(entry, from, to) {
  ed <- entry$res$ed
  n <- nrow(ed)
  if (entry$res$revcomp) {
    from <- unname(COMPLEMENT[from])
    to   <- unname(COMPLEMENT[to])
  }
  keep <- ed$guide.seq == from
  if (!any(keep)) return(NULL)
  pos <- if (entry$res$revcomp) n + 1 - ed$guide.position else ed$guide.position
  pval <- ed[[paste0(to, ".pval")]][keep]
  data.frame(id = entry$id, folder = entry$folder, pos = pos[keep],
             perc = ed[[paste0(to, ".perc")]][keep],
             sig = !is.na(pval) & pval < entry$res$p_cutoff,
             stringsAsFactors = FALSE)
}

plot_compare <- function(entries, change) {
  bases <- strsplit(change, ">")[[1]]
  d <- do.call(rbind, lapply(unname(entries), edit_values, from = bases[1], to = bases[2]))
  if (is.null(d)) return(NULL)
  longest <- max(vapply(entries, function(e) nrow(e$res$ed), numeric(1)))
  names.by.id <- vapply(entries, function(e) e$file, character(1))
  d$id <- factor(d$id, levels = rev(names(entries)))
  d$face <- ifelse(d$sig, "bold", "plain")
  ggplot(d, aes(x = pos, y = id)) +
    geom_tile(aes(fill = perc), colour = "white") +
    geom_text(aes(label = round(perc), fontface = face,
                  colour = perc > 60), size = 4.5) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "#1f2d3d"), guide = "none") +
    scale_fill_gradient(low = "#f4f6f8", high = "#1f6f8b", limits = c(0, 100)) +
    scale_x_continuous(breaks = seq_len(longest), limits = c(0.5, longest + 0.5),
                       expand = c(0, 0)) +
    scale_y_discrete(labels = names.by.id) +
    facet_grid(folder ~ ., scales = "free_y", space = "free_y") +
    labs(x = "Spacer position (5'-3')", y = NULL, fill = paste0("% ", bases[2])) +
    theme_minimal(base_size = 14) +
    theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0))
}


# ---- Page -----------------------------------------------------------

page_style <- "
body { background: #f4f6f8; color: #1f2d3d; }
h2 { font-weight: 600; margin: 22px 0 4px; }
.lead-line { color: #5b6b7b; margin-bottom: 18px; }
.well, .tab-content { background: #fff; border: 1px solid #dde3e9; border-radius: 8px;
  box-shadow: none; }
.tab-content { padding: 18px 22px; border-top-left-radius: 0; margin-bottom: 40px; }
.tab-content h4 { margin-top: 26px; font-weight: 600; }
.btn-primary { background: #1f6f8b; border-color: #1f6f8b; }
.hint { color: #5b6b7b; font-size: 13px; }
.scroll { overflow-x: auto; }
.badge-OK, .badge-CHECK, .badge-FAILED { padding: 2px 9px; border-radius: 10px;
  font-size: 12px; font-weight: 600; }
.badge-OK { background: #d5efdd; color: #17603a; }
.badge-CHECK { background: #fce8b2; color: #6b4a00; }
.badge-FAILED { background: #f8c9c4; color: #8a1c12; }
"

changes <- c("C>T", "A>G", "G>A", "T>C", "C>G", "C>A", "A>C", "A>T",
             "G>C", "G>T", "T>A", "T>G")

ui <- fluidPage(
  tags$head(tags$title("EditR batch"), tags$style(HTML(page_style))),
  h2("EditR batch"),
  p(class = "lead-line", "Base editing from every Sanger file in a folder"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      textInput("folder", "Folder with .ab1 files", width = "100%",
                placeholder = "Paste a path or click Browse"),
      actionButton("browse", "Browse..."),
      p(class = "hint", style = "margin-top:8px", "Subfolders are included."),
      textInput("spacer", "Spacer sequence (5'-3', no PAM)", width = "100%"),
      checkboxInput("revcomp", "Spacer is the reverse complement of the read", FALSE),
      numericInput("pcut", "P-value cutoff", 0.01, min = 0, max = 1, step = 0.01),
      checkboxInput("save", "Save an Excel file in each folder", TRUE),
      actionButton("run", "Analyse folder", class = "btn-primary", width = "100%"),
      p(class = "hint", style = "margin-top:12px",
        "Different spacers or manual trimming? Put a guides.csv in that folder with the ",
        "columns file, spacer, revcomp, trim5, trim3. It replaces the spacer settings here.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("All files", uiOutput("overview")),
        tabPanel("Compare files",
                 selectInput("change", "Edit to show (spacer strand)", changes),
                 p(class = "hint", "Percent of the edited base at each position. ",
                   "Bold numbers are significant."),
                 uiOutput("compare_area")),
        tabPanel("One file",
                 selectInput("file", "File", choices = character(0), width = "100%"),
                 uiOutput("file_area"))
      )
    )
  )
)


# ---- Server ---------------------------------------------------------

server <- function(input, output, session) {
  rv <- reactiveValues(ran = FALSE, table = NULL, entries = list(),
                       saved = character(0), problems = character(0))

  observeEvent(input$browse, {
    picked <- tryCatch({
      if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
        rstudioapi::selectDirectory()
      } else if (.Platform$OS.type == "windows") {
        utils::choose.dir()
      } else {
        stop("no folder picker")
      }
    }, error = function(e) {
      showNotification("The folder window isn't available here. Paste the path instead.",
                       type = "warning")
      NULL
    })
    if (length(picked) == 1 && !is.na(picked) && nzchar(picked)) {
      updateTextInput(session, "folder", value = path.expand(picked))
    }
  })

  observeEvent(input$run, {
    complain <- function(text) showNotification(text, type = "error", duration = 10)

    # "Copy as path" on Windows adds quotes
    path <- gsub("^[\"']+|[\"']+$", "", trimws(input$folder))
    if (!nzchar(path) || !dir.exists(path)) return(complain("That folder doesn't exist."))
    pcut <- input$pcut
    if (length(pcut) != 1 || is.na(pcut) || pcut <= 0 || pcut >= 1) {
      return(complain("The p-value cutoff should be between 0 and 1."))
    }

    root <- normalizePath(path, winslash = "/")
    folders <- list.dirs(root, recursive = TRUE)
    files <- lapply(folders, function(d) {
      sort(list.files(d, pattern = "\\.ab1$", ignore.case = TRUE))
    })
    has <- lengths(files) > 0
    folders <- folders[has]
    files <- files[has]
    if (length(folders) == 0) return(complain("No .ab1 files found in that folder."))

    total <- sum(lengths(files))
    tables <- list(); entries <- list()
    saved <- character(0); problems <- character(0)

    withProgress(message = "Analysing", value = 0, {
      tick <- function(f) incProgress(1 / total, detail = f)
      for (i in seq_along(folders)) {
        folder <- folders[i]
        label <- if (folder == root) basename(root) else substring(folder, nchar(root) + 2)
        out <- tryCatch(
          run_folder(folder, files[[i]], input$spacer, isTRUE(input$revcomp), pcut,
                     isTRUE(input$save), tick),
          error = function(e) {
            problems <<- c(problems, paste0(label, " skipped: ", conditionMessage(e)))
            NULL
          })
        if (is.null(out)) next
        saved <- c(saved, out$saved)
        problems <- c(problems, out$problem)

        tab <- cbind(id = "", Folder = label, out$summary, stringsAsFactors = FALSE)
        for (f in names(out$results)) {
          id <- paste0("f", length(entries) + 1)
          entries[[id]] <- list(id = id, folder = label, file = f, res = out$results[[f]])
          tab$id[tab$File == f] <- id
        }
        tables[[length(tables) + 1]] <- tab
      }
    })

    rv$table <- do.call(rbind, tables)
    rv$entries <- entries
    rv$saved <- saved
    rv$problems <- problems
    rv$ran <- TRUE

    # Files grouped by folder in the drop-down
    labels <- vapply(entries, function(e) e$folder, character(1))
    choices <- lapply(split(entries, factor(labels, levels = unique(labels))), function(g) {
      as.list(setNames(vapply(g, function(e) e$id, character(1)),
                       vapply(g, function(e) e$file, character(1))))
    })
    updateSelectInput(session, "file",
                      choices = if (length(choices) > 0) choices else character(0))
    updateTabsetPanel(session, "tabs", selected = "All files")
  })

  # Clicking a file name in the table opens it
  observeEvent(input$pick, {
    updateSelectInput(session, "file", selected = input$pick)
    updateTabsetPanel(session, "tabs", selected = "One file")
  })

  output$overview <- renderUI({
    if (!rv$ran) return(p("Choose a folder, enter your spacer, then click Analyse folder."))
    notes <- lapply(rv$problems, function(x) div(class = "alert alert-danger", x))
    tab <- rv$table
    if (is.null(tab)) return(tagList(notes))

    n <- table(factor(tab$Status, levels = c("OK", "CHECK", "FAILED")))
    rows <- lapply(seq_len(nrow(tab)), function(i) {
      r <- tab[i, ]
      name <- if (nzchar(r$id)) {
        tags$a(href = "#", r$File, onclick = paste0(
          "Shiny.setInputValue('pick', '", r$id, "', {priority: 'event'}); return false;"))
      } else {
        r$File
      }
      tags$tr(tags$td(r$Folder), tags$td(name),
              tags$td(span(class = paste0("badge-", r$Status), r$Status)),
              tags$td(r[["Significant edits (spacer strand)"]]), tags$td(r$Notes))
    })
    tagList(
      notes,
      p(strong(paste(nrow(tab), "files:")),
        paste0(n[["OK"]], " OK, ", n[["CHECK"]], " to check, ", n[["FAILED"]], " failed. "),
        "Click a file name to see its plots."),
      div(class = "scroll", tags$table(
        class = "table table-hover",
        tags$thead(tags$tr(lapply(c("Folder", "File", "Status", "Significant edits",
                                    "Notes"), tags$th))),
        tags$tbody(rows))),
      if (length(rv$saved) > 0) {
        tagList(h4("Excel files saved"),
                tags$ul(lapply(rv$saved, tags$li)))
      }
    )
  })

  output$compare_area <- renderUI({
    if (length(rv$entries) == 0) return(p("No analysed files yet."))
    groups <- length(unique(vapply(rv$entries, function(e) e$folder, character(1))))
    height <- 130 + 34 * length(rv$entries) + 12 * groups
    plotOutput("compare", height = paste0(height, "px"))
  })

  output$compare <- renderPlot({
    req(length(rv$entries) > 0)
    p <- plot_compare(rv$entries, input$change)
    validate(need(!is.null(p), "No spacer has that starting base."))
    p
  })

  chosen <- reactive({
    req(input$file)
    entry <- rv$entries[[input$file]]
    req(entry)
    entry$res
  })

  output$file_area <- renderUI({
    if (length(rv$entries) == 0) return(p("No analysed files yet."))
    res <- chosen()
    tagList(
      if (nzchar(res$notes)) div(class = "alert alert-warning", res$notes),
      p(strong("Significant edits (spacer strand): "),
        if (length(res$edits) > 0) paste(res$edits, collapse = ", ") else "none"),
      if (res$revcomp) {
        p(class = "hint", "The plots and tables below follow the read, so they show the ",
          "reverse complement of your spacer.")
      },
      h4("Chromatogram"), plotOutput("chromatogram", height = "300px"),
      h4("Percent of each base"), plotOutput("tiles", height = "330px"),
      h4("Background bases"),
      p(class = "hint", "The line is the significance cutoff."),
      plotOutput("bars", height = "560px"),
      h4("Signal and noise"),
      p(class = "hint", "The shaded area is the spacer. Hover to find positions for trimming."),
      plotlyOutput("noise", height = "360px"),
      h4("Base information"), div(class = "scroll", tableOutput("baseinfo")),
      h4("Editing table"), div(class = "scroll", tableOutput("detail"))
    )
  })

  output$chromatogram <- renderPlot({
    res <- chosen()
    chromatogram(obj = res$basecalls, showcalls = "none", showhets = FALSE,
                 trim5 = res$coord$start - 1,
                 trim3 = length(res$basecalls@primarySeq) - res$coord$end,
                 width = res$coord$end - res$coord$start + 1)
  })
  output$tiles <- renderPlot(plot_tiles(chosen()))
  output$bars  <- renderPlot(plot_bars(chosen()))
  output$noise <- renderPlotly(plot_noise(chosen()))
  output$baseinfo <- renderTable(chosen()$baseinfo, digits = 3)
  output$detail <- renderTable({
    d <- chosen()$detail
    for (b in BASES) {
      d[[paste(b, "%")]] <- sprintf("%.1f", d[[paste(b, "%")]])
      d[[paste(b, "p value")]] <- formatC(d[[paste(b, "p value")]], format = "e", digits = 1)
    }
    d
  })
}

shinyApp(ui, server)
