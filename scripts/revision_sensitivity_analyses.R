# revision_sensitivity_analyses.R -- sensitivity analyses reported in Sections 4.1.1 and 4.4 of the revised paper.
# - filler-accuracy subsets (accuracy > .50, >= .60) and filler accuracy as a continuous moderator
# - AN vs. IN simple effect at "was" with 95% Wald confidence intervals: main analysis, first presentations only,
#   5,000 ms and no upper cutoff, without "collapse" (random slopes for the contrast by participant and by pair)
# - BIC values behind the approximate Bayes factor for the animacy x alternation interaction at "was"
# - interaction at "being" on the log scale
# - AN-IN / IA-IN differences at "was" predicted from the surprisal-RT relation estimated on the filler sentences
# Input: data/human_rt_all_trials.csv, data/lm_words_all.csv
# Run from the repository root: Rscript scripts/revision_sensitivity_analyses.R > results/revision_sensitivity_analyses.txt
suppressPackageStartupMessages({library(lme4);library(lmerTest);library(dplyr)})
options(width=200, dplyr.summarise.inform=FALSE)
w <- read.csv("data/human_rt_all_trials.csv") %>% rename(pres=presentation) %>%
  mutate(correct=case_when(type=="filler_gram" ~ as.numeric(accepted==1), type=="filler_ungram" ~ as.numeric(accepted==0), TRUE ~ NA_real_))  # filler judgment accuracy
fa <- w %>% filter(type!="target") %>% distinct(subject,item,type,correct) %>% group_by(subject) %>% summarise(facc=mean(correct))
cat("filler acc quantiles:", round(quantile(fa$facc,c(0,.25,.5,.75,1)),3), " n<=.50:", sum(fa$facc<=.5), " n<.60:", sum(fa$facc<.6), "\n")
it <- w %>% filter(type!="target") %>% distinct(subject,item,type,correct) %>% group_by(type,item) %>% summarise(acc=round(mean(correct),2))
cat("item accuracy, ungrammatical fillers:", it$acc[it$type=="filler_ungram"], "\n grammatical fillers:", it$acc[it$type=="filler_gram"], "\n")
tw <- w %>% distinct(subject,toeic); cat("TOEIC: n",nrow(tw)," mean",round(mean(tw$toeic),2)," sd",round(sd(tw$toeic),2)," range",range(tw$toeic)," quartiles",quantile(tw$toeic,c(.25,.5,.75)),"\n")
tg0 <- w %>% filter(type=="target", wpos %in% 7:8, !is.na(rt)) %>% left_join(fa,by="subject") %>%
  mutate(anim=ifelse(animacy=="animate",.5,-.5), alt=ifelse(alternation=="alternating",.5,-.5), subject=factor(subject), pair=factor(pair), facc_z=as.numeric(scale(facc)))
tg <- tg0 %>% filter(rt>=100, rt<=3000) %>% mutate(logrt=log(rt))
fx <- function(m,rows){ s<-as.data.frame(coef(summary(m))); s$term<-rownames(s); s<-s[s$term%in%rows,]; ci<-s$Estimate+outer(s$`Std. Error`,c(-1.96,1.96)); paste(sprintf("%s b=%.3f [%.3f, %.3f] t=%.2f p=%.3g", s$term, s$Estimate, ci[,1], ci[,2], s$`t value`, s$`Pr(>|t|)`), collapse=" | ") }
C3 <- c("anim","alt","anim:alt")
cat("\n== filler-accuracy sensitivity (was / being)\n")
for(p in 7:8){ d<-filter(tg,wpos==p); cat("pos",p,"\n")
  cat("  all (n=71):      ", fx(lmer(logrt~anim*alt+(1|subject)+(1|pair),d,REML=FALSE),C3),"\n")
  d1<-filter(d,facc>.5); cat("  acc>.50 (n=",n_distinct(d1$subject),"): ", fx(lmer(logrt~anim*alt+(1|subject)+(1|pair),d1,REML=FALSE),C3),"\n")
  d2<-filter(d,facc>=.6); cat("  acc>=.60 (n=",n_distinct(d2$subject),"): ", fx(lmer(logrt~anim*alt+(1|subject)+(1|pair),d2,REML=FALSE),C3),"\n")
  cat("  x accuracy (z):  ", fx(lmer(logrt~anim*alt*facc_z+(1|subject)+(1|pair),d,REML=FALSE),c("anim","alt","anim:alt","anim:facc_z","alt:facc_z","anim:alt:facc_z")),"\n") }
cat("\n== AN vs IN at was: robustness, with 95% CI (by-subject and by-pair slopes, uncorrelated)\n")
se <- function(d,lab){ dd<-d %>% filter(condition%in%c("AN","IN")) %>% mutate(x=ifelse(condition=="AN",.5,-.5)); m<-suppressWarnings(suppressMessages(lmer(logrt~x+(1+x||subject)+(1+x||pair),dd,REML=FALSE))); m2<-lmer(logrt~x+(1|subject)+(1|pair),dd,REML=FALSE)
  mr<-suppressWarnings(suppressMessages(lmer(rt~x+(1+x||subject)+(1+x||pair),dd,REML=FALSE)))
  cat(sprintf("%-22s n=%d | slopes: %s | intercepts: %s | raw ms: %s\n", lab, nrow(dd), fx(m,"x"), fx(m2,"x"), fx(mr,"x"))) }
d7 <- filter(tg,wpos==7); se(d7,"main (<=3000)")
se(filter(d7,pres==1),"first presentation")
se(tg0 %>% filter(wpos==7,rt>=100,rt<=5000) %>% mutate(logrt=log(rt)),"<=5000")
se(tg0 %>% filter(wpos==7,rt>=100) %>% mutate(logrt=log(rt)),"no upper cutoff")
se(filter(d7,pair!=16),"without collapse")
se(filter(d7,facc>.5),"filler acc > .50")
cat("\n== BIC for interaction at was (ML, same random effects)\n")
m1<-lmer(logrt~anim*alt+(1|subject)+(1|pair),d7,REML=FALSE); m0<-lmer(logrt~anim+alt+(1|subject)+(1|pair),d7,REML=FALSE); cat("BIC with:",round(BIC(m1),2)," without:",round(BIC(m0),2)," dBIC:",round(BIC(m1)-BIC(m0),2)," BF01:",round(exp((BIC(m1)-BIC(m0))/2),1)," n=",nobs(m1),"\n")
cat("\n== log RT interaction at being\n"); cat(fx(lmer(logrt~anim*alt+(1|subject)+(1|pair),filter(tg,wpos==8),REML=FALSE),C3),"\n")
cat("\n== predicted AN-IN and IA-IN at was (ms) from filler-estimated slopes\n")
lw <- read.csv("data/lm_words_all.csv"); fl <- w %>% filter(type!="target", !is.na(rt), rt>=100, rt<=3000) %>% mutate(subject=factor(subject), itemf=factor(item))
st <- distinct(w %>% filter(type=="target"), item, condition)
for(mk in unique(lw$model)){ d <- fl %>% left_join(lw %>% filter(model==mk) %>% select(item,wpos,surprisal,prev_surprisal,wlen,prev_wlen,zipf,prev_zipf,nw), by=c("item","wpos")) %>% filter(wpos>2, wpos<nw)
  cc <- coef(summary(suppressMessages(lmer(rt~surprisal+prev_surprisal+wlen+prev_wlen+zipf+prev_zipf+wpos+(1+surprisal||subject)+(1|itemf), d, REML=FALSE))))
  pr <- lw %>% filter(model==mk, item<=32, wpos==7) %>% left_join(st,by="item") %>% mutate(pred=cc["surprisal",1]*surprisal+cc["prev_surprisal",1]*prev_surprisal) %>% group_by(condition) %>% summarise(p=mean(pred)); v<-setNames(pr$p,pr$condition)
  cat(sprintf("%-13s AN-IN %.1f ms  IA-IN %.1f ms  AA-AN %.1f ms\n", mk, v["AN"]-v["IN"], v["IA"]-v["IN"], v["AA"]-v["AN"])) }

cat("\n== additional checks: random-slope versions and singular fits\n")
SL <- logrt~anim*alt+(1+anim*alt||subject)+(1+anim||pair)
rs <- function(lab, f, d){ m<-suppressWarnings(suppressMessages(lmerTest::lmer(f,d,REML=FALSE))); s<-as.data.frame(coef(summary(m))); cat("\n##",lab," n=",nobs(m)," singular=",isSingular(m),"\n"); print(round(s[-1,c("Estimate","Std. Error","t value","Pr(>|t|)")],4)) }
for(p in c("was","being")){ d<-w %>% filter(type=="target",position==p,!is.na(rt),rt>=100,rt<=3000) %>% mutate(logrt=log(rt),anim=ifelse(animacy=="animate",.5,-.5),alt=ifelse(alternation=="alternating",.5,-.5),subject=factor(subject),pair=factor(pair),toeic_z=as.numeric(scale(toeic)))
  rs(paste(p,"without break/close/shut/collapse, random slopes"), SL, filter(d,!pair%in%c(1,4,5,16)))
  rs(paste(p,"x TOEIC, random slopes"), logrt~anim*alt*toeic_z+(1+anim*alt||subject)+(1+anim||pair), d)
  if(p=="was"){ dn<-d %>% filter(condition%in%c("AN","IN")) %>% mutate(x=ifelse(condition=="AN",.5,-.5))
    rs("was AN-IN raw RT, random slopes", rt~x+(1+x||subject)+(1+x||pair), dn)
    rs("was AN-IN log RT, random slopes", logrt~x+(1+x||subject)+(1+x||pair), dn)
    for(cc in list(c("AA","IA",TRUE),c("IA","IN",FALSE),c("AA","AN",FALSE))){ dc<-d %>% filter(condition%in%cc[1:2]) %>% mutate(x=ifelse(condition==cc[1],.5,-.5))
      f <- if(cc[3]=="TRUE") logrt~x+(1+x||subject)+(1+x||pair) else logrt~x+(1+x||subject)+(1|pair)
      rs(paste("was",cc[1],"-",cc[2],"log RT"), f, dc) } } }
