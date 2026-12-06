library(tidyverse)
library(ggResidpanel)
library(rstatix)
library(ggplot2)


asmbly_tble <- read.csv('/Users/ecar/Williams Lab Dropbox/Eric Carmichael/Comp_Can_inter/PC9/checks/Assembly_participation_tbl.csv')

lm_ass <- lm(Member ~ sess + j20 + sess:j20, data = asmbly_tble)
> resid_panel(lm_ass,
              +             plots = c("resid", "qq", "ls", "cookd"),
              +             smoother = TRUE)

 resid_panel(lm_ass,
              +             plots = c("resid", "qq", "ls", "cookd"),
              +             smoother = TRUE)

ggplot(asmbly_tble,
         +        aes(x = j20, y = Member,
                      +            colour = sess, group = sess)) +
  +     geom_jitter(width = 0.05) +
  +     stat_summary(fun = mean, geom = "point", size = 3) +
  +     stat_summary(fun = mean, geom = "line") +
  +     scale_colour_brewer(palette = "Dark2")

ggplot(asmbly_tble,
         +        aes(x = j20, y = NonMember,
                      +            colour = sess, group = sess)) +
  +     geom_jitter(width = 0.05) +
  +     stat_summary(fun = mean, geom = "point", size = 3) +
  +     stat_summary(fun = mean, geom = "line") +
  +     scale_colour_brewer(palette = "Dark2")



anova(lm(Member ~ sess * j20, data = asmbly_tble))
anova(lm(NonMember ~ sess * j20, data = asmbly_tble))
