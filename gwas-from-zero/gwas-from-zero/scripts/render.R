# Turns rmd/*.Rmd into chapters/*.md and runs all code on the way. Run from the top folder of the book:
#   Rscript scripts/render.R          all chapters, in order
#   Rscript scripts/render.R 7 13     only chapters 7 and 13 (they need the files made by earlier chapters)
Sys.setenv(LC_ALL = "C.UTF-8")          # so that symbols such as × and − are written correctly
want <- as.integer(commandArgs(TRUE))
files <- sort(list.files("rmd", "\\.Rmd$"))
if (length(want)) files <- files[as.integer(substr(files, 1, 2)) %in% want]
top <- getwd()
for (f in files) {
  t0 <- Sys.time()
  code <- sprintf('setwd("%s/rmd"); knitr::knit("%s", "../chapters/%s", quiet = TRUE, envir = new.env())', top, f, sub("Rmd$", "md", f))
  if (system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)))) stop("failed: ", f)
  message(f, "  ", round(difftime(Sys.time(), t0, units = "secs")), " s")
}
