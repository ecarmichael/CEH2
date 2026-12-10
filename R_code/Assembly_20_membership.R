library(tidyverse)
library(ggResidpanel)
library(rstatix)
library(ggplot2)


asmbly_tble <- read.csv('/Users/ecar/Williams Lab Dropbox/Eric Carmichael/Comp_Can_inter/PC9/checks/Assembly_participation_tbl.csv')

asmbly_tble <- na.omit(asmbly_tble)


lm_ass <- lm(Member ~ sess + j20 + sess:j20, data = asmbly_tble)
resid_panel(lm_exercise,
            plots = c("resid", "qq", "ls", "cookd"),
            smoother = TRUE)


ggplot(asmbly_tble,aes(x = j20, y = Member,colour = sess, group = sess)) +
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

# Try the ART test since the data is not normal. 

library(ARTool)

asmbly_tble$sess <- as.factor(asmbly_tble$sess)
asmbly_tble$j20 <- as.factor(asmbly_tble$j20)

model_art <- art(NonMember ~ j20 * sess, data = asmbly_tble)

summary(model_art)

anova(model_art)

art.con(model_art, "j20:sess", adjust = "holm")
