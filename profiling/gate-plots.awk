# gate-plots.awk — wrap every make_graphic(...) -> dev.off() span in `if(MAKE_PLOTS){ ... }`.
# Spans are 1:1 and non-nested in both INFERNO plot scripts (verified: 47 in COLOC, 24 in lncRNA).
# A span OPENS at a make_graphic CALL line (not the `<- function` definition, not a comment) and
# CLOSES at the next dev.off(). Only device-drawing code is wrapped -> result tables are untouched,
# and `on` (MAKE_PLOTS=TRUE) runs byte-identically. Handles multi-line make_graphic() calls (the
# brace goes before the first line of the call, the `}` after the paired dev.off).
BEGIN { inspan = 0 }
{
  if (inspan == 0 && $0 ~ /make_graphic\(/ && $0 !~ /<-[ \t]*function/ && $0 !~ /^[ \t]*#/) {
    print "if(MAKE_PLOTS){"
    print $0
    inspan = 1
    next
  }
  if (inspan == 1 && $0 ~ /dev\.off\(/) {
    print $0
    print "}"
    inspan = 0
    next
  }
  print $0
}
