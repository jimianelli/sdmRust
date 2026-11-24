.sdmrust_symbols <- new.env(parent = emptyenv())
.sdmrust_C <- function(.native_name, ...) {
  symbol <- .sdmrust_symbols[[.native_name]]
  if (is.null(symbol)) {
    dll <- if ('sdmRust' %in% names(getLoadedDLLs())) {
      'sdmRust'
    } else {
      grep('^libsdmrust', names(getLoadedDLLs()), value = TRUE)[1L]
    }
    symbol <- getNativeSymbolInfo(.native_name, PACKAGE = dll)
    .sdmrust_symbols[[.native_name]] <- symbol
  }
  .C(symbol, ...)
}
