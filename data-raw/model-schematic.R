# Draws vignettes/figures/model-schematic.svg, the schematic in
# vignette("model"). Run from the package root.
library(ggplot2)
library(epidist)

cutoff <- 30
cases <- data.frame(
  case = factor(
    c("Died", "Recovered", "Unresolved", "Unresolved, recent"),
    levels = rev(c("Died", "Recovered", "Unresolved", "Unresolved, recent"))
  ),
  onset = c(2, 5, 17, 26),
  end = c(14, 24, cutoff, cutoff),
  outcome = c("Death", "Recovery", NA, NA),
  label = c("d", "r", "t", "t"),
  stringsAsFactors = FALSE
)
cases$mid <- (cases$onset + cases$end) / 2
unresolved <- cases[is.na(cases$outcome), ]
outcomes <- cases[!is.na(cases$outcome), ]

schematic <- ggplot(cases, aes(y = case)) +
  geom_vline(xintercept = cutoff, linetype = "dashed") +
  geom_segment(aes(x = onset, xend = end, yend = case), linewidth = 0.8) +
  geom_segment(
    data = unresolved, aes(x = end, xend = end + 6, yend = case),
    linetype = "dotted", linewidth = 0.8
  ) +
  geom_text(
    data = unresolved, aes(x = end + 7, label = "?"), size = 4
  ) +
  annotate(
    "text",
    x = cutoff, y = 4.45, label = "cut-off",
    hjust = -0.1, size = 3.5
  ) +
  geom_point(aes(x = onset), shape = 21, fill = "white", size = 3) +
  geom_point(
    data = outcomes, aes(x = end, colour = outcome, shape = outcome),
    size = 3.5, stroke = 1.2
  ) +
  geom_text(aes(x = mid, label = label), vjust = -0.8, fontface = "italic") +
  scale_shape_manual(values = c(Death = 4, Recovery = 17)) +
  scale_colour_epidist() +
  scale_x_continuous(
    "Day of the outbreak",
    limits = c(0, cutoff + 8),
    breaks = seq(0, cutoff, by = 10)
  ) +
  labs(y = NULL, colour = NULL, shape = NULL) +
  theme_epidist() +
  theme(legend.position = "bottom")

ggsave(
  file.path("vignettes", "figures", "model-schematic.svg"), schematic,
  width = 6.5, height = 3.2
)
