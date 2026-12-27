# revision_analyses.R -- analyses added in the revision (Section 4.1.1 of the paper).
# Input : data/human_rt_all_trials.csv (all words of all 64 sentences; raw RT in ms; see data/README_revision.md)
# Run from the repository root:  Rscript scripts/revision_analyses.R > results/revision_analyses.txt
# Blocks: A exclusion rates by cell; B random intercepts vs. random slopes; C simple effects; D BIC-approximated
# Bayes factor for the interaction; E trimming sensitivity; F first presentation / trial order;
# G conditional on judgment; H TOEIC moderator; I raw RT; J verbs flagged by Nelson (2021); K omnibus LRTs.
suppressPackageStartupMessages({library(lme4);library(lmerTest);library(dplyr);library(tidyr)})
options(width=200, dplyr.summarise.inform=FALSE)
w <- read.csv("data/human_rt_all_trials.csv") %>% rename(pres=presentation)
tg <- w %>% filter(type=="target", wpos>=4, wpos<=8, !is.na(rt)) %>%
  mutate(anim=ifelse(animacy=="animate",.5,-.5), alt=ifelse(alternation=="alternating",.5,-.5),
         subject=factor(subject), pair=factor(pair), position=factor(position,levels=c("Verb","Det","NP2","was","being")),
         toeic_z=as.numeric(scale(toeic)), trial_c=(trial-32.5)/18.5, acc_c=accepted-.5, pres_c=pres-1.5)
trim <- function(d, lo=100, hi=3000) d %>% filter(rt>=lo, rt<=hi) %>% mutate(logrt=log(rt))
fx <- function(m, rows=NULL){ s<-as.data.frame(coef(summary(m))); s$term<-rownames(s); if(!is.null(rows)) s<-s[s$term %in% rows,]
  out <- s[,c("term","Estimate","Std. Error",grep("t value",names(s),value=T),grep("Pr",names(s),value=T))]; names(out)<-c("term","b","se","t","p")[1:ncol(out)]
  out$b<-round(out$b,3); out$se<-round(out$se,3); out$t<-round(out$t,2); if("p"%in%names(out)) out$p<-signif(out$p,3); rownames(out)<-NULL; out }
show <- function(lab, m, rows=NULL){ cat("\n##",lab," n=",nobs(m)," singular=",isSingular(m),"\n"); print(fx(m,rows)) }
d0 <- trim(tg)

cat("\n===== A. exclusion by cell (%)\n")
ex <- tg %>% group_by(condition,position) %>% summarise(n=n(), lt100=round(100*mean(rt<100),1), gt3000=round(100*mean(rt>3000),1), gt5000=round(100*mean(rt>5000),1))
print(as.data.frame(ex)); cat("overall:", round(100*mean(tg$rt<100|tg$rt>3000),2), " lt100:", sum(tg$rt<100),"\n")

cat("\n===== B. per-position LMM: intercepts only vs maximal\n")
for(p in levels(d0$position)){ d<-filter(d0,position==p)
  show(paste(p,"intercepts"), lmer(logrt~anim*alt+(1|subject)+(1|pair),d,REML=FALSE), c("anim","alt","anim:alt"))
  m <- suppressWarnings(suppressMessages(lmer(logrt~anim*alt+(1+anim*alt||subject)+(1+anim||pair),d,REML=FALSE)))
  show(paste(p,"slopes(uncorr)"), m, c("anim","alt","anim:alt")) }

cat("\n===== C. simple effects (ms and log) \n")
se1 <- function(d,c1,c2,lab,byPairSlope){ dd<-d %>% filter(condition%in%c(c1,c2)) %>% mutate(x=ifelse(condition==c1,.5,-.5))
  f <- if(byPairSlope) logrt~x+(1+x||subject)+(1+x||pair) else logrt~x+(1+x||subject)+(1|pair)
  m<-suppressWarnings(suppressMessages(lmer(f,dd,REML=FALSE))); cat(lab," singular=",isSingular(m)," "); print(fx(m,"x"))
  cat("   raw ms diff (participant means):", round(mean(tapply(dd$rt[dd$condition==c1],dd$subject[dd$condition==c1],mean)-tapply(dd$rt[dd$condition==c2],dd$subject[dd$condition==c2],mean),na.rm=T)),"\n")}
for(p in c("was","being","NP2")){ d<-filter(d0,position==p); cat("--",p,"\n")
  se1(d,"AN","IN","AN-IN",TRUE); se1(d,"AA","IA","AA-IA",TRUE); se1(d,"IA","IN","IA-IN",FALSE); se1(d,"AA","AN","AA-AN",FALSE) }

cat("\n===== D. BIC-approx Bayes factor for interaction (BF01 = evidence for no interaction)\n")
for(p in c("was","being")){ d<-filter(d0,position==p)
  m1<-lmer(logrt~anim*alt+(1|subject)+(1|pair),d,REML=FALSE); m0<-lmer(logrt~anim+alt+(1|subject)+(1|pair),d,REML=FALSE)
  cat(p," BF01=",round(exp((BIC(m1)-BIC(m0))/2),2),"\n") }

cat("\n===== E. trimming sensitivity (intercept models; was, being)\n")
for(p in c("was","being")){ dd<-filter(tg,position==p)
  d5<-trim(dd,100,5000); dn<-trim(dd,100,1e9)
  dsd<-dn %>% group_by(subject) %>% mutate(z=(logrt-mean(logrt))/sd(logrt)) %>% ungroup()
  # per-participant SD over all five positions
  alln<-trim(tg,100,1e9) %>% group_by(subject) %>% mutate(z=(logrt-mean(logrt))/sd(logrt)) %>% ungroup() %>% filter(abs(z)<=3, position==p)
  for(nm in c("d5","dn","alln")){ d<-get(nm); show(paste(p,nm,"excl%=",round(100*(1-nrow(d)/nrow(dd)),1)), lmer(logrt~anim*alt+(1|subject)+(1|pair),d,REML=FALSE), c("anim","alt","anim:alt"))
    print(round(tapply(d$rt,d$condition,mean))) } }

cat("\n===== F. first presentation only; trial order\n")
for(p in c("NP2","was","being")){ d<-filter(d0,position==p)
  show(paste(p,"first only"), lmer(logrt~anim*alt+(1|subject)+(1|pair),filter(d,pres==1),REML=FALSE), c("anim","alt","anim:alt"))
  print(round(tapply(d$rt[d$pres==1],d$condition[d$pres==1],mean)))
  show(paste(p,"second only"), lmer(logrt~anim*alt+(1|subject)+(1|pair),filter(d,pres==2),REML=FALSE), c("anim","alt","anim:alt"))
  show(paste(p,"x presentation"), lmer(logrt~anim*alt*pres_c+(1|subject)+(1|pair),d,REML=FALSE))
  show(paste(p,"+ trial order"), lmer(logrt~anim*alt+trial_c+(1|subject)+(1|pair),d,REML=FALSE)) }

# ---------------------------------------------------------------- second block
suppressPackageStartupMessages({library(lme4);library(lmerTest);library(dplyr);library(tidyr)})
options(width=200, dplyr.summarise.inform=FALSE)
w <- read.csv("data/human_rt_all_trials.csv") %>% rename(pres=presentation)
tg <- w %>% filter(type=="target", wpos>=4, wpos<=8, !is.na(rt)) %>%
  mutate(anim=ifelse(animacy=="animate",.5,-.5), alt=ifelse(alternation=="alternating",.5,-.5),
         subject=factor(subject), pair=factor(pair), position=factor(position,levels=c("Verb","Det","NP2","was","being")),
         toeic_z=as.numeric(scale(toeic)), acc_c=accepted-.5)
d0 <- tg %>% filter(rt>=100, rt<=3000) %>% mutate(logrt=log(rt))
fx <- function(m, rows=NULL){ s<-as.data.frame(coef(summary(m))); s$term<-rownames(s); if(!is.null(rows)) s<-s[s$term %in% rows,]
  out <- s[,c("term","Estimate","Std. Error",grep("t value",names(s),value=T),grep("Pr",names(s),value=T))]; names(out)<-c("term","b","se","t","p")[1:ncol(out)]
  out$b<-round(out$b,3); out$se<-round(out$se,3); out$t<-round(out$t,2); if("p"%in%names(out)) out$p<-signif(out$p,3); rownames(out)<-NULL; out }
show <- function(lab, m, rows=NULL){ cat("\n##",lab," n=",nobs(m)," singular=",isSingular(m),"\n"); print(fx(m,rows)) }
C3<-c("anim","alt","anim:alt")
cat("\n===== G. conditional on judgment\n")
print(with(distinct(tg,subject,item,condition,accepted), round(100*tapply(accepted,condition,mean),1)))
for(p in c("was","being")){ d<-filter(d0,position==p)
  show(paste(p,"x judgment"), lmer(logrt~anim*alt*acc_c+(1|subject)+(1|pair),d,REML=FALSE))
  show(paste(p,"accepted only"), lmer(logrt~anim*alt+(1|subject)+(1|pair),filter(d,accepted==1),REML=FALSE),C3)
  show(paste(p,"rejected only"), lmer(logrt~anim*alt+(1|subject)+(1|pair),filter(d,accepted==0),REML=FALSE),C3)
  print(round(with(d,tapply(rt,list(condition,accepted),mean)))) }
cat("\n===== H. TOEIC moderator\n")
for(p in c("was","being")){ d<-filter(d0,position==p)
  show(paste(p,"x TOEIC"), lmer(logrt~anim*alt*toeic_z+(1|subject)+(1|pair),d,REML=FALSE))
  dn<-filter(d,alternation=="non-alternating"); show(paste(p,"non-alt: anim x TOEIC"), lmer(logrt~anim*toeic_z+(1|subject)+(1|pair),dn,REML=FALSE))
  da<-filter(d,alternation=="alternating"); show(paste(p,"alt: anim x TOEIC"), lmer(logrt~anim*toeic_z+(1|subject)+(1|pair),da,REML=FALSE)) }
# acceptance by TOEIC
j<-distinct(tg,subject,item,pair,anim,alt,accepted,toeic_z)
g<-glmer(accepted~anim*alt*toeic_z+(1|subject)+(1|pair),j,family=binomial); cat("\n## acceptance ~ cues x TOEIC\n"); print(round(coef(summary(g)),3))
cat("\n===== I. raw RT (ms)\n")
for(p in c("was","being")){ d<-filter(d0,position==p); m<-lmer(rt~anim*alt+(1|subject)+(1|pair),d,REML=FALSE); show(paste(p,"raw"),m,C3) }
cat("\n===== J. without break/close/shut/collapse (pairs 1,4,5,16); collapse recoded\n")
print(distinct(tg,pair,verb,alternation) %>% arrange(pair))
for(p in c("was","being")){ d<-filter(d0,position==p)
  show(paste(p,"minus 4 verbs"), lmer(logrt~anim*alt+(1|subject)+(1|pair),filter(d,!pair%in%c(1,4,5,16)),REML=FALSE),C3)
  d2<-d %>% mutate(alt=ifelse(pair==16,.5,alt)); show(paste(p,"collapse as alternating"), lmer(logrt~anim*alt+(1|subject)+(1|pair),d2,REML=FALSE),C3)
  dn<-filter(d,alternation=="non-alternating",pair!=16) %>% mutate(x=anim); show(paste(p,"AN-IN without collapse"), lmer(logrt~x+(1|subject)+(1|pair),dn,REML=FALSE),"x") }
cat("per-pair animacy diff at was (log), non-alternating:\n"); print(d0 %>% filter(position=="was") %>% group_by(pair,verb,alternation,animacy) %>% summarise(m=mean(logrt)) %>% tidyr::pivot_wider(names_from=animacy,values_from=m) %>% mutate(diff=round(animate-inanimate,3)) %>% select(pair,verb,alternation,diff) %>% as.data.frame())
cat("\n===== K. omnibus, sum-coded position, type-III LRT via model-matrix columns\n")
contrasts(d0$position)<-contr.sum(5)
X<-model.matrix(~anim*alt*position,d0); colnames(X)<-make.names(colnames(X)); dd<-cbind(d0[,c("logrt","subject","pair")],X[,-1])
full<-lmer(as.formula(paste("logrt~",paste(colnames(X)[-1],collapse="+"),"+(1|subject)+(1|pair)")),dd,REML=FALSE)
terms<-list(anim="^anim$",alt="^alt$",position="^position[0-9]$","anim:alt"="^anim\\.alt$","anim:position"="^anim\\.position[0-9]$","alt:position"="^alt\\.position[0-9]$","anim:alt:position"="^anim\\.alt\\.position")
for(nm in names(terms)){ drop<-grep(terms[[nm]],colnames(X)[-1],value=TRUE); keep<-setdiff(colnames(X)[-1],drop)
  red<-lmer(as.formula(paste("logrt~",paste(keep,collapse="+"),"+(1|subject)+(1|pair)")),dd,REML=FALSE); a<-anova(red,full)
  cat(sprintf("%-20s chisq(%d)=%.2f p=%.3g\n",nm,a$Df[2],a$Chisq[2],a$`Pr(>Chisq)`[2])) }
