# Never probe/use X11 or Cairo on macOS. Prefer an installed ragg device.
open_web_png_device <- function(filename,width,height,dpi=96,bg="white") {
  if (requireNamespace("ragg",quietly=TRUE)) {
    ragg::agg_png(filename=filename,width=width,height=height,units="in",res=dpi,background=bg)
  } else if (identical(Sys.info()[["sysname"]],"Darwin")) {
    grDevices::png(filename=filename,width=width,height=height,units="in",res=dpi,bg=bg,type="quartz")
  } else if (.Platform$OS.type=="windows") {
    grDevices::png(filename=filename,width=width,height=height,units="in",res=dpi,bg=bg,type="windows")
  } else {
    grDevices::png(filename=filename,width=width,height=height,units="in",res=dpi,bg=bg,type="cairo")
  }
  invisible(grDevices::dev.cur())
}

# svglite retains text as SVG <text>, and plots as editable vector objects.
# Disable showtext BEFORE opening the device: its hooks otherwise outline text.
editable_svg_device <- function(file, width, height, bg="white", ...) {
  if (requireNamespace("showtext", quietly=TRUE)) showtext::showtext_auto(FALSE)
  svglite::svglite(file=file, width=width, height=height, bg=bg, ...)
}
