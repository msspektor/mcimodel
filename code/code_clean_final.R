##### Non-MPT Results #####

gen_file <- "../data/GendCat_rtmpt.csv"
emo_file <- "../data/EmoCat_rtmpt.csv"

# ---------------------------------------------------------
# Helpers
# ---------------------------------------------------------

prep <- function(file, task) {
  d <- read.csv(file, stringsAsFactors = FALSE)
  d <- d[d$tree %in% 1:4, ]
  d$face <- c("AM", "HM", "AW", "HW")[d$tree]
  num <- as.integer(substr(d$cat, 2, 3))
  d$first <- num %% 2 == 1
  d$cong <- d$face %in% c("AM", "HW")
  if (task == "gender") {
    target <- d$face %in% c("AM", "HM")
  } else {
    target <- d$face %in% c("AM", "AW")
  }
  d$correct <- d$first == target
  d
}

# Summary of a vector of participant-level differences.
stat <- function(d) {
  d <- round(d[!is.na(d)], 8)
  ci <- t.test(d)$conf.int
  w <- wilcox.test(d, exact = FALSE, correct = FALSE)
  list(n = length(d), mean = mean(d),
       median = median(d), lo = ci[1], hi = ci[2],
       V = unname(w$statistic), p = w$p.value)
}

# Per participant: mean latency of the trials selected by
# `second` minus mean latency of the remaining trials.
# Participants without trials on both sides are dropped.
pair_diff <- function(x, second) {
  a <- tapply(x$rt[second], x$subj[second], mean)
  b <- tapply(x$rt[!second], x$subj[!second], mean)
  ids <- intersect(names(a), names(b))
  as.vector(a[ids] - b[ids])
}

out <- function(label, s) {
  cat(sprintf("  %s\n", label))
  cat(sprintf(
    "    n = %d, mean = %.3f, median = %.3f\n",
    s$n, s$mean, s$median))
  cat(sprintf(
    "    95%% CI [%.3f, %.3f], V = %.1f, p = %.3g\n",
    s$lo, s$hi, s$V, s$p))
}



gen <- prep(gen_file, "gender")
emo <- prep(emo_file, "emotion")

# ---------------------------------------------------------
# 1. Size of the data set (p. 20)
#    "about ten trials per participant and face, and
#     errors on about 13% of the trials"
# ---------------------------------------------------------

cat("\n1. Data set (p. 20)\n")
for (task in c("gender", "emotion")) {
  d <- if (task == "gender") gen else emo
  # Trials in each participant-by-face cell.
  cells <- as.vector(table(d$subj, d$face))
  err <- 100 * mean(!d$correct)
  cat(sprintf(
    "  %s: %d participants, %d trials\n",
    task, length(unique(d$subj)), nrow(d)))
  cat(sprintf(
    "    trials per participant and face: %.2f",
    mean(cells)))
  cat(sprintf(" (range %d to %d)\n",
              min(cells), max(cells)))
  cat(sprintf("    errors: %.2f%% of trials\n", err))
}

# ---------------------------------------------------------
# 2. Equality constraint on response proportions (p. 7)
# ---------------------------------------------------------

cat("\n2. Response proportions (p. 7)\n")

# Gender task: effect of expression (angry minus happy)
# on "Man" responses, for male and for female faces.
p <- tapply(gen$first, list(gen$subj, gen$face), mean)
eM <- 100 * (p[, "AM"] - p[, "HM"])
eW <- 100 * (p[, "AW"] - p[, "HW"])
s <- stat(eW - eM)
# Same contrast with the sign the manuscript's W has
# (congruent minus incongruent).
s_neg <- stat(eM - eW)
cat(sprintf("  gender: male faces %.3f points,",
            mean(eM)))
cat(sprintf(" female faces %.3f points\n", mean(eW)))
out("gender: female-face effect minus male-face effect",
    s)
cat(sprintf("    V with the sign reversed = %.1f\n",
            s_neg$V))

raw <- (p[, "AM"] + p[, "HW"]) / 2 -
  (p[, "AW"] + p[, "HM"]) / 2
w_raw <- wilcox.test(raw, exact = FALSE,
                     correct = FALSE)
cat(sprintf(
  "    V without rounding = %.1f (%d nonzero)\n",
  w_raw$statistic, sum(raw != 0)))


# Emotion task: effect of gender (male minus female) on
# "Angry" responses, for angry and for happy faces.
p <- tapply(emo$first, list(emo$subj, emo$face), mean)
eA <- 100 * (p[, "AM"] - p[, "AW"])
eH <- 100 * (p[, "HM"] - p[, "HW"])
sH <- stat(eH)
s <- stat(eA - eH)
cat(sprintf("  emotion: angry faces %.3f points,",
            mean(eA)))
cat(sprintf(" happy faces %.3f points\n", mean(eH)))
out("emotion: happy-face effect on its own", sH)
out("emotion: angry-face effect minus happy-face effect",
    s)

# ---------------------------------------------------------
# 3. Latency equalities (p. 11)
#    Incongruent minus congruent, in ms. For one response,
#    the trials of the two faces of a pair are pooled.
#    For both responses, the four face means are weighted
#    equally.
# ---------------------------------------------------------

cat("\n3. Latency equalities (p. 11)\n")

lat_eq <- function(d) {
  x1 <- d[d$first, ]
  x2 <- d[!d$first, ]
  m <- tapply(d$rt, list(d$subj, d$face), mean)
  both <- (m[, "AW"] + m[, "HM"]) / 2 -
    (m[, "AM"] + m[, "HW"]) / 2
  list(first = stat(pair_diff(x1, !x1$cong)),
       second = stat(pair_diff(x2, !x2$cong)),
       both = stat(both))
}

g <- lat_eq(gen)
out("gender, \"Man\" responses", g$first)
out("gender, \"Woman\" responses", g$second)
out("gender, both responses", g$both)

e <- lat_eq(emo)
out("emotion, \"Happy\" responses", e$second)
out("emotion, \"Angry\" responses", e$first)
out("emotion, both responses", e$both)

# ---------------------------------------------------------
# 4. Errors against correct responses (p. 12)
#    Error minus correct, in ms, within participant and
#    face. Only participants with at least one error and
#    one correct response to the face enter.
# ---------------------------------------------------------

cat("\n4. Error minus correct (p. 12)\n")

err_diff <- function(d, f) {
  x <- d[d$face == f, ]
  stat(pair_diff(x, !x$correct))
}

for (f in c("HM", "AW")) {
  out(paste("gender,", f), err_diff(gen, f))
}

for (f in c("HM", "AW")) {
  out(paste("emotion,", f), err_diff(emo, f))
}

# ---------------------------------------------------------
# 5. Signal detection section (p. 18)
# ---------------------------------------------------------

# "Faces that were classified more accurately were, by
#  and large, also classified faster."
# "correct responses being found to be slower for
#  incongruent than for congruent faces (by a mean of 23
#  and 21 ms)"
sdt <- function(d, task) {
  x <- d[d$correct, ]
  acc <- 100 * colMeans(
    tapply(d$correct, list(d$subj, d$face), mean))
  lat <- colMeans(
    tapply(x$rt, list(x$subj, x$face), mean),
    na.rm = TRUE)
  cat(sprintf("  %s, accuracy (%%) and mean latency",
              task))
  cat(" of correct responses (ms):\n")
  for (f in c("AM", "HM", "HW", "AW")) {
    cat(sprintf("    %s: %.1f, %.1f\n",
                f, acc[f], lat[f]))
  }
  cat(sprintf("    rank correlation = %.2f\n",
              cor(acc, lat, method = "spearman")))
  s <- stat(pair_diff(x, !x$cong))
  out(paste0(task, ", correct responses, ",
             "incongruent minus congruent"), s)
  s
}
sg <- sdt(gen, "gender")
se <- sdt(emo, "emotion")

















######################################################
###### hierarchical MPT of categorical data only #####
######################################################




library(TreeBUGS)

tabe <- read.csv("../data/FreqTable_Emo.csv")[,-1]
tabg <- read.csv("../data/FreqTable_Gend.csv")[,-1]
colnames(tabe) <- colnames(tabg) <- 1:24


list.files()

fitg <- traitMPT(eqnfile = "MCI_eqn.eqn", data = tabg, n.adapt = 50000, n.iter = 150000)
fite <- traitMPT(eqnfile = "MCI_eqn.eqn", data = tabe, n.adapt = 50000, n.iter = 150000)


postg <- getSamples(fitg)
str(postg)
psgg11 <- c(postg[[1]][,1],postg[[2]][,1],postg[[3]][,1])
pseg11 <- (1-psgg11)*c(postg[[1]][,4],postg[[2]][,4],postg[[3]][,4])

psgg12 <- c(postg[[1]][,2],postg[[2]][,2],postg[[3]][,2])
pseg12 <- (1-psgg12)*c(postg[[1]][,5],postg[[2]][,5],postg[[3]][,5])

psgg21 <- c(postg[[1]][,3],postg[[2]][,3],postg[[3]][,3])
pseg21 <- (1-psgg21)*c(postg[[1]][,6],postg[[2]][,6],postg[[3]][,6])


poste <- getSamples(fite)
head(poste[[1]])
psge11 <- c(poste[[1]][,1],poste[[2]][,1],poste[[3]][,1])
psee11 <- (1-psge11)*c(poste[[1]][,4],poste[[2]][,4],poste[[3]][,4])

psge12 <- c(poste[[1]][,2],poste[[2]][,2],poste[[3]][,2])
psee12 <- (1-psge12)*c(poste[[1]][,5],poste[[2]][,5],poste[[3]][,5])

psge21 <- c(poste[[1]][,3],poste[[2]][,3],poste[[3]][,3])
psee21 <- (1-psge21)*c(poste[[1]][,6],poste[[2]][,6],poste[[3]][,6])


head(postg[[1]])
### GENDER CLASSIFICATION
# unambiguous
round(quantile(psgg11,c(0.5,0.025,0.975)),2)
round(quantile(pseg11,c(0.5,0.025,0.975)),2)

#emotion ambiguous
round(quantile(psgg12,c(0.5,0.025,0.975)),2)
round(quantile(pseg12,c(0.5,0.025,0.975)),2)

# gender ambiguous
round(quantile(psgg21,c(0.5,0.025,0.975)),2)
round(quantile(pseg21,c(0.5,0.025,0.975)),2)

### EMOTION CLASSIFICATION
# unambiguous
round(quantile(psge11,c(0.5,0.025,0.975)),2)
round(quantile(psee11,c(0.5,0.025,0.975)),2)

#gender ambiguous
round(quantile(psge12,c(0.5,0.025,0.975)),2)
round(quantile(psee12,c(0.5,0.025,0.975)),2)

# emotion ambiguous
round(quantile(psge21,c(0.5,0.025,0.975)),2)
round(quantile(psee21,c(0.5,0.025,0.975)),2)



postgi <- getParam(fitg,par="theta",stat="mean")

GPS11 <- transformedParameters(fitg,
list("ipsgg11 = C1_11", "ipsge11 = (1-C1_11)*C2_11"),
level = "individual"
)

GPS12 <- transformedParameters(fitg,
list("ipsgg12 = C1_12", "ipsge12 = (1-C1_12)*C2_12"),
level = "individual"
)

GPS21 <- transformedParameters(fitg,
list("ipsgg21 = C1_21", "ipsge21 = (1-C1_21)*C2_21"),
level = "individual"
)

# 11 unambiguous
ipsgg11 <- (apply(rbind(GPS11[[1]],GPS11[[2]],GPS11[[3]]),2,mean)[1:298])
ipsge11 <- (apply(rbind(GPS11[[1]],GPS11[[2]],GPS11[[3]]),2,mean)[299:596])

# 12 emotion ambiguous
ipsgg12 <- (apply(rbind(GPS12[[1]],GPS12[[2]],GPS12[[3]]),2,mean)[1:298])
ipsge12 <- (apply(rbind(GPS12[[1]],GPS12[[2]],GPS12[[3]]),2,mean)[299:596])

# 21 gender ambiguous
ipsgg21 <- (apply(rbind(GPS21[[1]],GPS21[[2]],GPS21[[3]]),2,mean)[1:298])
ipsge21 <- (apply(rbind(GPS21[[1]],GPS21[[2]],GPS21[[3]]),2,mean)[299:596])


# sanity checks
median(ipsgg11)
median(ipsge11)

median(ipsgg12)
median(ipsge12)

median(ipsgg21)
median(ipsge21)


mean(ipsgg12 > ipsgg11) # does gender go up when emotion is ambiguous?
mean(ipsge21 > ipsge11) # does emotion go up when gender is ambiguous?




# emotion-classification task

EPS11 <- transformedParameters(fite,
list("ipseg11 = C1_11", "ipsee11 = (1-C1_11)*C2_11"),
level = "individual"
)

EPS12 <- transformedParameters(fite,
list("ipseg12 = C1_12", "ipsee12 = (1-C1_12)*C2_12"),
level = "individual"
)

EPS21 <- transformedParameters(fite,
list("ipseg21 = C1_21", "ipsee21 = (1-C1_21)*C2_21"),
level = "individual"
)

# 11 unambiguous
ipseg11 <- (apply(rbind(EPS11[[1]],EPS11[[2]],EPS11[[3]]),2,mean)[1:295])
ipsee11 <- (apply(rbind(EPS11[[1]],EPS11[[2]],EPS11[[3]]),2,mean)[296:590])

# 12 emotion ambiguous
ipseg12 <- (apply(rbind(EPS12[[1]],EPS12[[2]],EPS12[[3]]),2,mean)[1:295])
ipsee12 <- (apply(rbind(EPS12[[1]],EPS12[[2]],EPS12[[3]]),2,mean)[296:590])

# 21 gender ambiguous
ipseg21 <- (apply(rbind(EPS21[[1]],EPS21[[2]],EPS21[[3]]),2,mean)[1:295])
ipsee21 <- (apply(rbind(EPS21[[1]],EPS21[[2]],EPS21[[3]]),2,mean)[296:590])


#sanity checks
median(ipseg11)
median(ipsee11)

median(ipseg12)
median(ipsee12)

median(ipseg21)
median(ipsee21)


mean(ipsee12 > ipsee11) # does emotion go up when gender is ambiguous?
mean(ipseg21 > ipseg11) # does emotion go up when gender is ambiguous?







################
### RT-MPT #####
################




library(rtmpt)

#### gender judgments

genDF <- read.csv("../data/GendCat_rtmpt.csv")

table(genDF[,"cat"])

sel <- genDF[,"cat"] %in% c("t01", "t02", "t03", "t04",  "t05",  "t06",  "t07",  "t08")

## gender data for unambiguous faces

dat <- genDF[sel,]
head(dat)


## MCI MODELS
# Gender-First
genEQN="
1   ;   t01   ;   D11
1   ;   t01   ;   (1-D11)*A11
1   ;   t02   ;   (1-D11)*(1-A11)*g11
1   ;   t01   ;   (1-D11)*(1-A11)*(1-g11)
2   ;   t03   ;   D11
2   ;   t04   ;   (1-D11)*A11
2   ;   t04   ;   (1-D11)*(1-A11)*g11
2   ;   t03   ;   (1-D11)*(1-A11)*(1-g11)
3   ;   t06   ;   D11
3   ;   t05   ;   (1-D11)*A11
3   ;   t06   ;   (1-D11)*(1-A11)*g11
3   ;   t05   ;   (1-D11)*(1-A11)*(1-g11)
4   ;   t08   ;   D11
4   ;   t08   ;   (1-D11)*A11
4   ;   t08   ;   (1-D11)*(1-A11)*g11
4   ;   t07   ;   (1-D11)*(1-A11)*(1-g11)
"
# Emotion-First
emoEQN="
1   ;   t01   ;   A11
1   ;   t01   ;   (1-A11)*D11
1   ;   t02   ;   (1-A11)*(1-D11)*g11
1   ;   t01   ;   (1-A11)*(1-D11)*(1-g11)
2   ;   t04   ;   A11
2   ;   t03   ;   (1-A11)*D11
2   ;   t04   ;   (1-A11)*(1-D11)*g11
2   ;   t03   ;   (1-A11)*(1-D11)*(1-g11)
3   ;   t05   ;   A11
3   ;   t06   ;   (1-A11)*D11
3   ;   t06   ;   (1-A11)*(1-D11)*g11
3   ;   t05   ;   (1-A11)*(1-D11)*(1-g11)
4   ;   t08   ;   A11
4   ;   t08   ;   (1-A11)*D11
4   ;   t08   ;   (1-A11)*(1-D11)*g11
4   ;   t07   ;   (1-A11)*(1-D11)*(1-g11)
"

# create a model lists
gen_trm <- to_ertmpt_model(eqn_file = genEQN)
emo_trm <- to_ertmpt_model(eqn_file = emoEQN)

# restricting guessing latencies to zero (as done by Klein and Sherman).
gen_trm$params$taus[, 3] <- 0
emo_trm$params$taus[, 3] <- 0

# transform data for rtmpt model fitting
gdat_gen_first <- to_ertmpt_data(raw_data = dat, model = gen_trm)
gdat_emo_first <- to_ertmpt_data(raw_data = dat, model = emo_trm)


# Gender-First Model
g_gen_first <- fit_ertmpt(model = gen_trm,
                        data = gdat_gen_first,
                        n.chains = 3,
                        n.iter = 10000,
                        n.burnin = 2000,
                        n.thin = 20,
                        Rhat_max = 1.1,
                        Irep = 2000,
                        prior_params = NULL,
                        indices = TRUE,
                        save_log_lik = FALSE)



summary(g_gen_first)
#Saving model
#save(ggendFirst, file="GGendFirst_allDF.Rdata")



# Emotion-First Model
g_emo_first <- fit_ertmpt(model = emo_trm,
                        data = gdat_emo_first,
                        n.chains = 3,
                        n.iter = 10000,
                        n.burnin = 2000,
                        n.thin = 20,
                        Rhat_max = 1.1,
                        Irep = 2000,
                        prior_params = NULL,
                        indices = TRUE,
                        save_log_lik = FALSE)


#Saving model
#save(gemoFirst, file="GEmoFirst_allDF.Rdata")



### model comparison ###

d <- g_gen_first$indices$LOO$pointwise[, "looic"] -
     g_emo_first$indices$LOO$pointwise[, "looic"]

delta <- sum(d)
se <- sqrt(length(d)*var(d))

delta + c(0,-1.96*se,1.96*se)




### emotion data ###
emoDF <- read.csv("../data/EmoCat_rtmpt.csv")


sel <- emoDF[,"cat"] %in% c("t01", "t02", "t03", "t04",  "t05",  "t06",  "t07",  "t08")

## gender data for unambiguous faces

dat <- emoDF[sel,]


# transform data for rtmpt model fitting
edat_gen_first <- to_ertmpt_data(raw_data = dat, model = gen_trm)
edat_emo_first <- to_ertmpt_data(raw_data = dat, model = emo_trm)


# Gender-First Model
e_gen_first <- fit_ertmpt(model = gen_trm,
                        data = edat_gen_first,
                        n.chains = 3,
                        n.iter = 10000,
                        n.burnin = 2000,
                        n.thin = 20,
                        Rhat_max = 1.1,
                        Irep = 2000,
                        prior_params = NULL,
                        indices = TRUE,
                        save_log_lik = FALSE)



# Emotion-First Model
e_emo_first <- fit_ertmpt(model = emo_trm,
                        data = edat_emo_first,
                        n.chains = 3,
                        n.iter = 10000,
                        n.burnin = 2000,
                        n.thin = 20,
                        Rhat_max = 1.1,
                        Irep = 2000,
                        prior_params = NULL,
                        indices = TRUE,
                        save_log_lik = FALSE)



### model comparison ###


d <- e_gen_first$indices$LOO$pointwise[, "looic"] -
     e_emo_first$indices$LOO$pointwise[, "looic"]

delta <- sum(d)
se <- sqrt(length(d)*var(d))

delta + c(0,-1.96*se,1.96*se)

