# revision_surprisal_analyses.R -- surprisal-based analyses added in the revision (Sections 4.2 and 4.4).
# Input: data/human_rt_all_trials.csv, data/lm_words_all.csv (surprisal, length and Zipf frequency for all words of the 64 sentences, six models)
# Run from the repository root: Rscript scripts/revision_surprisal_analyses.R > results/revision_surprisal_analyses.txt
suppressPackageStartupMessages({library(lme4);library(lmerTest);library(dplyr);library(tidyr)})
options(width=220, dplyr.summarise.inform=FALSE)
w <- read.csv("data/human_rt_all_trials.csv") %>% rename(pres=presentation); lw <- read.csv("data/lm_words_all.csv")
MODS <- c("gpt2-small","gpt2-medium","gpt2-large","smollm2-135m","smollm2-360m","smollm2-1.7b")
tg <- w %>% filter(type=="target", wpos>=4, wpos<=8, !is.na(rt), rt>=100, rt<=3000) %>%
  mutate(logrt=log(rt), anim=ifelse(animacy=="animate",.5,-.5), alt=ifelse(alternation=="alternating",.5,-.5),
         subject=factor(subject), pair=factor(pair), position=factor(position,levels=c("Verb","Det","NP2","was","being")))
r3 <- function(x) round(x,3)
cat("===== 1. Table A3 check: surprisal ~ anim*alt at was/being, lm vs lmer(1|pair)\n")
sm <- lw %>% filter(item<=32, wpos %in% 7:8) %>% left_join(distinct(w %>% filter(type=="target"), item, pair, animacy, alternation), by="item") %>%
  mutate(anim=ifelse(animacy=="animate",.5,-.5), alt=ifelse(alternation=="alternating",.5,-.5))
for(p in 7:8){ d6 <- sm %>% filter(wpos==p) %>% group_by(item,pair,anim,alt) %>% summarise(surprisal=mean(surprisal))
  cat("pos",p," six-model mean: lm\n"); print(r3(coef(summary(lm(surprisal~anim*alt,d6)))[,1:3]))
  cat(" lmer (1|pair)\n"); print(r3(coef(summary(lmer(surprisal~anim*alt+(1|pair),d6)))[,c(1,2,4)])) }
for(mk in MODS){ cc <- coef(summary(lmer(surprisal~anim*alt+(1|pair), filter(sm,model==mk,wpos==7)))); cat(sprintf("A3check %s was: anim %.2f (%.2f) alt %.2f (%.2f) int %.2f (%.2f)\n", mk, cc[2,1],cc[2,4],cc[3,1],cc[3,4],cc[4,1],cc[4,4])) }
cat("\n===== 2. model simple contrasts at was (bits), paired t over pairs for AN-IN; Welch for IA-IN\n")
for(mk in c(MODS,"mean6")){ d <- if(mk=="mean6") sm %>% filter(wpos==7) %>% group_by(item,pair,animacy,alternation) %>% summarise(surprisal=mean(surprisal)) %>% ungroup() else sm %>% filter(wpos==7, model==mk)
  na <- d %>% filter(alternation=="non-alternating") %>% select(pair,animacy,surprisal) %>% pivot_wider(names_from=animacy, values_from=surprisal)
  t1 <- t.test(na$animate, na$inanimate, paired=TRUE)
  ia <- d$surprisal[d$animacy=="inanimate" & d$alternation=="alternating"]; inn <- d$surprisal[d$animacy=="inanimate" & d$alternation=="non-alternating"]; t2 <- t.test(ia, inn)
  cat(sprintf("%-13s AN-IN %.2f bits t(7)=%.2f p=%.3f | IA-IN %.2f bits t(%.1f)=%.2f p=%.3f\n", mk, mean(na$animate-na$inanimate), t1$statistic, t1$p.value, mean(ia)-mean(inn), t2$parameter, t2$statistic, t2$p.value)) }
cat("\n===== 3. was/being: condition coefs with current+previous surprisal; logRT and raw RT\n")
for(p in c("was","being")){ d0 <- filter(tg, position==p)
  for(dv in c("logrt","rt")){ m0 <- lmer(as.formula(paste(dv,"~anim*alt+(1|subject)+(1|pair)")), d0, REML=FALSE); c0 <- coef(summary(m0))
    cat(sprintf("%s %s none: anim %.3f (%.2f) alt %.3f (%.2f) int %.3f (%.2f)\n", p, dv, c0["anim",1],c0["anim",4],c0["alt",1],c0["alt",4],c0["anim:alt",1],c0["anim:alt",4]))
    for(mk in MODS){ d <- d0 %>% left_join(lw %>% filter(model==mk) %>% select(item,wpos,surprisal,prev_surprisal), by=c("item","wpos"))
      m <- lmer(as.formula(paste(dv,"~anim*alt+surprisal+prev_surprisal+(1|subject)+(1|pair)")), d, REML=FALSE); cc <- coef(summary(m))
      mS <- lmer(as.formula(paste(dv,"~surprisal+prev_surprisal+(1|subject)+(1|pair)")), d, REML=FALSE); cs <- coef(summary(mS))
      cat(sprintf("  %-13s anim %.3f (%.2f) alt %.3f (%.2f) int %.3f (%.2f) | surp-only model: cur %.3f (%.2f) prev %.3f (%.2f)\n", mk, cc["anim",1],cc["anim",4],cc["alt",1],cc["alt",4],cc["anim:alt",1],cc["anim:alt",4], cs["surprisal",1],cs["surprisal",4],cs["prev_surprisal",1],cs["prev_surprisal",4])) } } }
cat("\n===== 4. multi-position model with spillover + frequency controls\n")
for(mk in MODS){ d <- tg %>% left_join(lw %>% filter(model==mk) %>% select(item,wpos,surprisal,prev_surprisal,wlen,prev_wlen,zipf,prev_zipf), by=c("item","wpos")) %>% mutate(z=as.numeric(scale(surprisal)), zp=as.numeric(scale(prev_surprisal)))
  ctl <- "+wlen+prev_wlen+zipf+prev_zipf"
  f <- function(cue, s) as.formula(paste("logrt ~", ifelse(cue,"anim*alt*position","position"), ctl, s, "+(1|subject)+(1|pair)"))
  b0 <- lmer(f(TRUE,""), d, REML=FALSE); b1 <- lmer(f(TRUE,"+z+zp"), d, REML=FALSE); n0 <- lmer(f(FALSE,""), d, REML=FALSE); n1 <- lmer(f(FALSE,"+z+zp"), d, REML=FALSE)
  a <- anova(b0,b1); cue0 <- anova(n0,b0)$Chisq[2]; cue1 <- anova(n1,b1)$Chisq[2]; cc <- coef(summary(b1))
  # original-style (no controls, current surprisal only) for comparison
  o0 <- lmer(logrt~anim*alt*position+wlen+(1|subject)+(1|pair), d, REML=FALSE); o1 <- update(o0,.~.+z); on0 <- lmer(logrt~position+wlen+(1|subject)+(1|pair), d, REML=FALSE); on1 <- update(on0,.~.+z)
  cat(sprintf("%-13s +ctl: surp z b=%.3f t=%.2f; prev b=%.3f t=%.2f; LRT(2)=%.2f p=%.3g; cue LR %.1f -> %.1f (%.1f%%) | orig-style: z t=%.2f LRT=%.2f cue %.1f -> %.1f (%.1f%%)\n", mk, cc["z",1],cc["z",4],cc["zp",1],cc["zp",4], a$Chisq[2], a$`Pr(>Chisq)`[2], cue0, cue1, 100*(1-cue1/cue0), coef(summary(o1))["z",4], anova(o0,o1)$Chisq[2], anova(on0,o0)$Chisq[2], anova(on1,o1)$Chisq[2], 100*(1-anova(on1,o1)$Chisq[2]/anova(on0,o0)$Chisq[2]))) }
cat("\n===== 5. filler-based link, then predicted vs observed condition effects\n")
fl <- w %>% filter(type!="target", !is.na(rt), rt>=100, rt<=3000) %>% mutate(logrt=log(rt), subject=factor(subject), item=factor(item))
cm <- tg %>% group_by(position, condition) %>% summarise(rt=mean(rt), logrt=mean(logrt))
v <- subset(cm, position == "was"); cat("Observed AN-IN at was (ms):", round(v$rt[v$condition == "AN"] - v$rt[v$condition == "IN"], 1), "\n")
obs <- function(p, dv){ x <- cm %>% filter(position==p); v <- setNames(x[[dv]], x$condition); c(anim=(v["AA"]+v["AN"]-v["IA"]-v["IN"])/2, alt=(v["AA"]+v["IA"]-v["AN"]-v["IN"])/2, int=(v["AA"]-v["IA"])-(v["AN"]-v["IN"])) }
for(set in c("all32","gram16")){ for(mk in MODS){
  d <- fl %>% filter(set=="all32" | type=="filler_gram") %>% mutate(itemn=as.integer(as.character(item))) %>% left_join(lw %>% filter(model==mk) %>% select(item,wpos,surprisal,prev_surprisal,wlen,prev_wlen,zipf,prev_zipf,nw), by=c("itemn"="item","wpos")) %>% filter(wpos>2, wpos<nw)
  out <- c()
  for(dv in c("rt","logrt")){ m <- suppressMessages(lmer(as.formula(paste(dv,"~surprisal+prev_surprisal+wlen+prev_wlen+zipf+prev_zipf+wpos+(1+surprisal||subject)+(1|item)")), d, REML=FALSE)); cc <- coef(summary(m))
    bs <- cc["surprisal",1]; bp <- cc["prev_surprisal",1]
    pr <- sm %>% filter(model==mk) %>% mutate(pred=bs*surprisal+bp*prev_surprisal, cond=paste0(ifelse(anim>0,"A","I"),ifelse(alt>0,"A","N"))) %>% group_by(wpos,cond) %>% summarise(pred=mean(pred))
    res <- sapply(7:8, function(pp){ v <- setNames(pr$pred[pr$wpos==pp], pr$cond[pr$wpos==pp]); c((v["AA"]+v["AN"]-v["IA"]-v["IN"])/2, (v["AA"]+v["IA"]-v["AN"]-v["IN"])/2, (v["AA"]-v["IA"])-(v["AN"]-v["IN"])) })
    out <- c(out, sprintf("%s: slope %.3f (t=%.2f) prev %.3f (t=%.2f) | pred was anim/alt/int %.3f/%.3f/%.3f ; being %.3f/%.3f/%.3f", dv, bs, cc["surprisal",4], bp, cc["prev_surprisal",4], res[1,1],res[2,1],res[3,1],res[1,2],res[2,2],res[3,2])) }
  cat(set, sprintf("%-13s n=%d\n   %s\n   %s\n", mk, nrow(d), out[1], out[2])) } }
cat("observed (cell means of trimmed data): was rt", round(obs("was","rt")), " logrt", r3(obs("was","logrt")), "| being rt", round(obs("being","rt")), " logrt", r3(obs("being","logrt")), "\n")
cat("\n===== 6. NP2 position-specific surprisal-adjusted\n")
d0 <- filter(tg, position=="NP2"); c0 <- coef(summary(lmer(logrt~anim*alt+(1|subject)+(1|pair), d0, REML=FALSE))); cat(sprintf("none: anim %.3f (%.2f) alt %.3f (%.2f) int %.3f (%.2f)\n", c0["anim",1],c0["anim",4],c0["alt",1],c0["alt",4],c0["anim:alt",1],c0["anim:alt",4]))
for(mk in MODS){ d <- d0 %>% left_join(lw %>% filter(model==mk) %>% select(item,wpos,surprisal,prev_surprisal), by=c("item","wpos")); cc <- coef(summary(lmer(logrt~anim*alt+surprisal+prev_surprisal+(1|subject)+(1|pair), d, REML=FALSE)))
  cat(sprintf("  %-13s anim %.3f (%.2f) alt %.3f (%.2f) int %.3f (%.2f) surp %.3f (%.2f) prev %.3f (%.2f)\n", mk, cc["anim",1],cc["anim",4],cc["alt",1],cc["alt",4],cc["anim:alt",1],cc["anim:alt",4],cc["surprisal",1],cc["surprisal",4],cc["prev_surprisal",1],cc["prev_surprisal",4])) }
