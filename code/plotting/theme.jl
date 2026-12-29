# Common look of all figures: Computer Modern fonts, math typeset by Makie's LaTeX engine (L"..." strings).
# No LaTeX installation is needed.
set_theme!(theme_latexfonts())
# decades only on logarithmic axes, labeled as 10^k
const DECADES = LogTicks(-12:12)
