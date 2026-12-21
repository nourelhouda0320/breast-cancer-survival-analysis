###############################################################################
# Analyse de survie - cancer du sein
# Kaplan-Meier, test du log-rank, modèle de Cox (exploratoire)
###############################################################################

## 0. PACKAGES ----------------------------------------------------------------
paquets <- c("readxl", "survival")
manquants <- paquets[!paquets %in% rownames(installed.packages())]
if (length(manquants) > 0) install.packages(manquants)
invisible(lapply(paquets, library, character.only = TRUE))

## 1. PARAMÈTRES (LA SEULE PARTIE À ADAPTER) ----------------------------------
fichier <- "Cancer de mama.xlsx"
feuille <- "data"
sauter  <- 0   # nombre de lignes à ignorer avant la ligne des titres

# À droite : le nom de la colonne dans la feuille "data"
colonnes <- c(
  temps      = "survival time",
  deces      = "death",
  age        = "Age",
  taille     = "size tumor",
  ganglions  = "lymph nodes",
  stade      = "tumor staging",
  her2       = "HER2",
  p53        = "P53",
  ki67       = "KI67",
  metastase  = "metastasis"
)

## 2. IMPORTATION -------------------------------------------------------------
if (!file.exists(fichier)) {
  stop("Fichier introuvable. Menu Session > Set Working Directory > To Source File Location")
}
brut <- as.data.frame(read_excel(fichier, sheet = feuille, skip = sauter,
                                 .name_repair = "minimal"))
# La feuille répète certaines colonnes (blocs pour le calculateur en ligne) :
# on garde seulement la première occurrence de chaque nom
brut <- brut[, !is.na(names(brut)) & names(brut) != "" & !duplicated(names(brut))]

cat("\nColonnes trouvées dans le fichier :\n")
print(names(brut))

absentes <- colonnes[!colonnes %in% names(brut)]
if (length(absentes) > 0) {
  stop("Corrigez ces noms dans la partie 1 : ", paste(absentes, collapse = ", "))
}

## 3. NETTOYAGE ET CODAGE -----------------------------------------------------
# Convertit en nombre (accepte la virgule décimale)
nombre <- function(x) suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)))))

# Convertit en 0/1
binaire <- function(x) {
  v <- tolower(trimws(as.character(x)))
  res <- rep(NA_real_, length(v))
  res[v %in% c("1", "+", "pos", "positif", "positive", "positivo", "sim", "yes", "oui")] <- 1
  res[v %in% c("0", "-", "neg", "négatif", "negative", "negativo", "não", "nao", "no", "non")] <- 0
  res
}

col <- function(nom) brut[[colonnes[[nom]]]]

d <- data.frame(
  temps     = nombre(col("temps")),
  deces     = binaire(col("deces")),
  age       = nombre(col("age")),
  taille    = nombre(col("taille")),
  ganglions = nombre(col("ganglions"))
)

d$age_g <- cut(d$age, c(-Inf, 50, Inf), right = FALSE,
               labels = c("<50 ans", ">=50 ans"))
d$taille_g <- cut(d$taille, c(-Inf, 5, Inf), right = FALSE,
                  labels = c("<5 cm", ">=5 cm"))
d$ganglions_g <- cut(d$ganglions, c(-Inf, 20, Inf), right = FALSE,
                     labels = c("<20", ">=20"))
d$stade <- factor(gsub("[^1-4]", "", as.character(col("stade"))),
                  levels = 1:4, labels = paste0("T", 1:4))
d$her2 <- factor(binaire(col("her2")), levels = c(0, 1), labels = c("Négatif", "Positif"))
d$p53  <- factor(binaire(col("p53")),  levels = c(0, 1), labels = c("Négatif", "Positif"))
d$metastase <- factor(binaire(col("metastase")), levels = c(0, 1),
                      labels = c("Absente", "Présente"))

# KI67 : en pourcentage, ou déjà en classes
ki <- nombre(col("ki67"))
if (all(!is.na(ki)) && max(ki) > 3) {
  d$ki67 <- cut(ki, c(-Inf, 25, 50, Inf), right = FALSE,
                labels = c("<25%", "25-50%", ">=50%"))
} else {
  d$ki67 <- factor(gsub(" ", "", col("ki67")),
                   levels = c("<25", "25-50", "50-75"))
}

d <- droplevels(d)

## 4. VÉRIFICATIONS -----------------------------------------------------------
dir.create("resultats", showWarnings = FALSE)

cat("\nNombre de patientes :", nrow(d), "\n")
cat("Nombre de décès     :", sum(d$deces, na.rm = TRUE), "\n")
cat("\nValeurs manquantes par variable (doit être 0 partout) :\n")
print(colSums(is.na(d)))

if (any(is.na(d$temps) | is.na(d$deces))) {
  stop("Temps ou décès manquant : vérifiez le fichier avant de continuer.")
}

## 5. STATISTIQUES DESCRIPTIVES -----------------------------------------------
quanti <- c("temps", "age", "taille", "ganglions")
descr <- data.frame(
  variable = quanti,
  moyenne  = sapply(d[quanti], mean,   na.rm = TRUE),
  mediane  = sapply(d[quanti], median, na.rm = TRUE),
  min      = sapply(d[quanti], min,    na.rm = TRUE),
  max      = sapply(d[quanti], max,    na.rm = TRUE)
)
print(descr, row.names = FALSE, digits = 4)
write.csv2(descr, "resultats/descriptif_quantitatif.csv", row.names = FALSE)

variables <- c(age_g = "Age", stade = "Stade tumoral", taille_g = "Taille tumorale",
               her2 = "HER2", p53 = "P53", ki67 = "KI67",
               ganglions_g = "Ganglions", metastase = "Métastases")

cat("\nEffectifs et décès par groupe :\n")
for (v in names(variables)) {
  cat("\n---", variables[[v]], "---\n")
  print(table(d[[v]], factor(d$deces, c(0, 1), c("Censuré", "Décès"))))
}

## 6. KAPLAN-MEIER ET LOG-RANK ------------------------------------------------
resultats <- data.frame()

for (v in names(variables)) {
  donnees <- d[!is.na(d[[v]]), c("temps", "deces")]
  donnees$groupe <- droplevels(d[[v]][!is.na(d[[v]])])
  if (nlevels(donnees$groupe) < 2) next
  
  ajust <- survfit(Surv(temps, deces) ~ groupe, data = donnees)
  test  <- survdiff(Surv(temps, deces) ~ groupe, data = donnees)
  ddl   <- length(test$n) - 1
  p     <- pchisq(test$chisq, ddl, lower.tail = FALSE)
  
  cat("\n=================", variables[[v]], "=================\n")
  print(ajust)   # effectifs, décès, médiane de survie
  print(test)
  
  resultats <- rbind(resultats, data.frame(
    variable = variables[[v]],
    khi2 = round(test$chisq, 2),
    ddl = ddl,
    p = signif(p, 3),
    significatif = ifelse(p < 0.05, "Oui", "Non")
  ))
  
  # Courbe de Kaplan-Meier (graphiques de base de R)
  couleurs <- c("#1b6ca8", "#d1495b", "#2e8b57")[seq_len(nlevels(donnees$groupe))]
  tracer <- function() {
    # traits pleins = survie, pointillés = IC 95 %, croix = censures
    plot(ajust, col = couleurs, lwd = 2, conf.int = FALSE, mark.time = TRUE,
         xlab = "Temps (mois)", ylab = "Probabilité de survie",
         main = paste("Survie globale selon :", variables[[v]]))
    for (i in seq_along(couleurs)) {
      lines(ajust[i], col = couleurs[i], lty = 3, conf.int = "only")
    }
    legend("bottomleft", bty = "n", col = couleurs, lwd = 2,
           legend = paste0(levels(donnees$groupe), " (n = ", ajust$n, ")"))
    mtext(paste("Log-rank : p =", signif(p, 3)), side = 3, line = 0.2)
  }
  tracer()                                   # affichage dans R
  png(paste0("resultats/KM_", v, ".png"), width = 2000, height = 1500, res = 250)
  tracer()                                   # enregistrement en image
  dev.off()
}

cat("\n===== TABLEAU RÉCAPITULATIF =====\n")
print(resultats, row.names = FALSE)
write.csv2(resultats, "resultats/tableau_logrank.csv", row.names = FALSE)

## 7. LIENS ENTRE VARIABLES ---------------------------------------------------
cat("\nStade x taille tumorale :\n"); print(table(d$stade, d$taille_g))
cat("\nHER2 x P53 :\n");              print(table(HER2 = d$her2, P53 = d$p53))

## 8. MODÈLE DE COX (EXPLORATOIRE) --------------------------------------------
# 8.1 Univarié : une variable à la fois
cox_uni <- data.frame()
for (v in names(variables)) {
  modele <- coxph(as.formula(paste("Surv(temps, deces) ~", v)), data = d)
  s <- summary(modele)
  cox_uni <- rbind(cox_uni, data.frame(
    modalite = rownames(s$conf.int),
    HR       = round(s$conf.int[, "exp(coef)"], 2),
    IC95_bas = round(s$conf.int[, "lower .95"], 2),
    IC95_haut = round(s$conf.int[, "upper .95"], 2),
    p        = signif(s$coefficients[, "Pr(>|z|)"], 3)
  ))
}
cat("\n===== COX UNIVARIÉ =====\n")
print(cox_uni, row.names = FALSE)
write.csv2(cox_uni, "resultats/cox_univarie.csv", row.names = FALSE)

# 8.2 Multivarié : 2 variables seulement, car il y a très peu de décès
cox_multi <- coxph(Surv(temps, deces) ~ taille_g + her2, data = d)
cat("\n===== COX MULTIVARIÉ (taille + HER2) =====\n")
print(summary(cox_multi))

cat("\nHypothèse des risques proportionnels (p > 0.05 = pas de violation détectée) :\n")
print(cox.zph(cox_multi))

## 9. TRAÇABILITÉ -------------------------------------------------------------
writeLines(capture.output(sessionInfo()), "resultats/session_R.txt")
cat("\nTerminé. Les fichiers sont dans :", normalizePath("resultats"), "\n")