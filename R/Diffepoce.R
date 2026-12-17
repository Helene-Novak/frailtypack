#' Difference of Expected Prognostic Observed Cross-Entropy (EPOCE) estimators
#' and its 95\% tracking interval between two joint models.
#' 
#' 
#' This function computes the difference of two EPOCE estimates (CVPOL and
#' MPOL) and its 95\% tracking interval between two joint models estimated
#' using \code{frailtyPenal}, \code{longiPenal} or \code{trivPenal}. Difference
#' in CVPOL is computed when the EPOCE was previously estimated on the same
#' dataset as used for estimation (using an approximated cross-validation), and
#' difference in MPOL is computed when the EPOCE was previously estimated on an
#' external dataset.
#' 
#' 
#' @details
#' From the EPOCE estimates and the individual contributions to the prognostic
#' observed log-likelihood obtained with \code{epoce} function on the same
#' dataset from two different estimated joint models, the difference of CVPOL
#' (or MPOL) and its 95\% tracking interval is computed. The 95\% tracking
#' interval is : Delta(MPOL) +/- qnorm(0.975)*sqrt(VARIANCE) for an external
#' dataset Delta(CVPOL) +/- qnorm(0.975)*sqrt(VARIANCE) for the dataset used in
#' \code{frailtyPenal}, \code{longiPenal} or \code{trivPenal} where
#' Delta(CVPOL) (or Delta(MPOL)) is the difference of CVPOL (or MPOL) of the
#' two joint models, and VARIANCE is the empirical variance of the difference
#' of individuals contributions to the prognostic observed log-likelihoods of
#' the two joint models.
#' 
#' Bivariate joint survival models (biv_surv = TRUE) can be compared provided
#' that EPOCE estimates are obtained for the same subjects, observed event
#' histories, prediction times, time units and validation method.
#' The estimators of EPOCE from arguments epoce1 and epoce2 must have been
#' computed on the same dataset and with the pred.times.
#' 
#' 
#' \bold{Comparison of joint frailty and bivariate joint survival models}
#'
#' Comparisons between two standard joint frailty models,
#' two bivariate joint survival models, or a standard joint frailty
#' model and a bivariate joint survival model are supported.
#'
#' When at least one model is bivariate, EPOCE estimates must be
#' obtained for the same subjects, observed event histories,
#' prediction times, time units and validation method.
#'
#' Mixed comparisons require at most one observed non-terminal
#' event per subject in the evaluation data.
#'
#' Individual contributions are aligned using subject identifiers.
#' Observed terminal and non-terminal event histories and terminal
#' risk sets must be identical.
#'
#' The standard joint frailty model retains the original
#' construction of the recurrent event history at prediction times.
#' Consequently, mixed comparisons may reflect differences both
#' in the fitted models and in the information included in the
#' predictive likelihood at the prediction time.
#'
#' For other comparisons, EPOCE estimates must be computed
#' on the same evaluation dataset, at the same prediction times
#' and using the same validation method.
#' 
#' The difference is computed as the EPOCE estimate of the first
#' model minus that of the second model.
#' Negative values indicate a lower estimated prognostic loss
#' for the first model, whereas positive values indicate a lower
#' estimated prognostic loss for the second model.
#' A tracking interval excluding zero indicates a difference
#' in predictive accuracy at the corresponding prediction time.
#' 
#' @usage Diffepoce(epoce1, epoce2)
#' @param epoce1 a first object inheriting from class epoce.
#' @param epoce2 a second object inheriting from class epoce.
#' @return \item{new.data}{a boolean which is FALSE if computation is done on
#' the same data as for estimation, and TRUE otherwise} \item{pred.times}{time
#' or vector of times used in the function} \item{DEPOCE}{the difference
#' between the two MPOL or CVPOL for each time} \item{TIinf}{lower confidence
#' band for the difference} \item{TIsup}{upper confidence band for the
#' difference}
#' \item{biv_surv}{Logical indicator equal to TRUE when both
#' models are bivariate joint survival models.}
#' \item{mixed.comparison}{Logical indicator equal to TRUE when
#' the comparison involves a standard joint frailty model and
#' a bivariate joint survival model.}
#' @references D. Commenges, B. Liquet, C. Proust-Lima (2012). Choice of
#' prognostic estimators in joint models by estimating differences of expected
#' conditional Kullback-Leibler risks. \emph{Biometrics}, \bold{68(2)},
#' 380-387.
#' @keywords misc
#' @export
#' @examples
#' 
#' 
#' \dontrun{
#' 
#' #Example for joint frailty models
#' data(readmission)
#' 
#' # first joint frailty model
#' joint1 <- frailtyPenal(Surv(t.start,t.stop,event)~ cluster(id) +
#'   dukes + charlson + sex + chemo + terminal(death),
#'   formula.terminalEvent = ~ dukes + charlson + sex + chemo ,
#'   data = readmission, n.knots = 8, kappa = c(2.11e+08,9.53e+11),
#'   recurrentAG=TRUE)
#' 
#' # second joint frailty model without dukes nor charlson as covariates
#' joint2 <- frailtyPenal(Surv(t.start,t.stop,event)~ cluster(id) +
#'   sex + chemo + terminal(death),
#'   formula.terminalEvent = ~ sex + chemo ,
#'   data = readmission, n.knots = 8, kappa = c(2.11e+08,9.53e+11),
#'   recurrentAG=TRUE)
#' 
#' temps <- c(200,500,800,1100)
#' 
#' # computation of estimators of EPOCE for the two models
#' epoce1 <- epoce(joint1,temps)
#' epoce2 <- epoce(joint2,temps)
#' 
#' # computation of the difference
#' diff <- Diffepoce(epoce1,epoce2)
#' 
#' print(diff)
#' plot(diff)
#' 
#' 
#' # Example for bivariate joint survival models
#' data(readmission)
#'
#' readmission_biv <- readmission[order(readmission$id,
#'                                     readmission$t.start,
#'                                     readmission$t.stop),]
#'
#' readmission_biv$event <- as.integer(readmission_biv$event==1 &
#'   ave(as.integer(readmission_biv$event==1),
#'       readmission_biv$id,FUN=cumsum)==1)
#'
#' # First bivariate joint survival model
#' biv1 <- frailtyPenal(
#'   Surv(t.start,t.stop,event)~cluster(id)+sex+dukes+terminal(death),
#'   formula.terminalEvent=~sex+dukes,
#'   data=readmission_biv,
#'   biv_surv=TRUE,Alpha="None",recurrentAG=TRUE,
#'   n.knots=10,kappa=c(100,100))
#'
#' # Second model without dukes
#' biv2 <- frailtyPenal(
#'   Surv(t.start,t.stop,event)~cluster(id)+sex+terminal(death),
#'   formula.terminalEvent=~sex,
#'   data=readmission_biv,
#'   biv_surv=TRUE,Alpha="None",recurrentAG=TRUE,
#'   n.knots=10,kappa=c(100,100))
#'
#' temps <- c(0,150,450)
#'
#' epoce1 <- epoce(biv1,temps)
#' epoce2 <- epoce(biv2,temps)
#'
#' diff_biv <- Diffepoce(epoce1,epoce2)
#'
#' print(diff_biv)
#' plot(diff_biv)
#'
#' # Comparison between a standard joint frailty model and a bivariate joint survival model.
#' # Both models are fitted on the same dataset 
#' # containing at most one observed non-terminal event per subject.
#'
#' joint_standard <- frailtyPenal(
#'   Surv(t.start, t.stop, event) ~
#'     cluster(id) + sex + dukes + terminal(death),
#'   formula.terminalEvent = ~ sex + dukes,
#'   data = readmission_biv,
#'   biv_surv = FALSE,
#'   Alpha = "None",
#'   recurrentAG = TRUE,
#'   RandDist = "LogN",
#'   hazard = "Weibull"
#' )
#'
#' epoce_standard <- epoce(joint_standard, temps)
#' epoce_biv <- epoce(biv1, temps)
#'
#' # Difference: bivariate minus standard joint frailty model
#' diff_mixed <- Diffepoce(epoce_biv, epoce_standard)
#'
#' print(diff_mixed)
#' plot(diff_mixed)
#'
#' # A negative difference indicates a lower prediction loss
#' # for the bivariate model.
#' # Interpretation should account for differences in the
#' # construction of the event history at prediction times.
#' 
#' 
#' #Example for joint models with a biomarker
#' data(colorectal)
#' data(colorectalLongi)
#' 
#' # Survival data preparation - only terminal events 
#' colorectalSurv <- subset(colorectal, new.lesions == 0)
#' 
#' # first joint model for a biomarker and a terminal event
#' modLongi <- longiPenal(Surv(time0, time1, state) ~ age +
#' treatment + who.PS, tumor.size ~  year*treatment + age +
#' who.PS, colorectalSurv, data.Longi =colorectalLongi,
#' random = c("1", "year"),  id = "id", link = "Random-effects", 
#' left.censoring = -3.33, hazard = "Weibull", 
#' method.GH = "Pseudo-adaptive")
#' 
#' # second joint model for a biomarker, recurrent events and a terminal event
#' # (computation takes around 30 minutes)
#' modTriv <- model.weib.RE.gap <-trivPenal(Surv(gap.time, new.lesions) 
#' ~ cluster(id) + age + treatment + who.PS + prev.resection + terminal(state),
#' formula.terminalEvent =~ age + treatment + who.PS + prev.resection, 
#' tumor.size ~ year * treatment + age + who.PS, data = colorectal,
#' data.Longi = colorectalLongi, random = c("1", "year"), id = "id", 
#' link = "Random-effects", left.censoring = -3.33, recurrentAG = FALSE,
#' hazard = "Weibull", method.GH="Pseudo-adaptive", n.nodes=7)
#' 
#' time <- c(1, 1.5, 2, 2.5)
#' 
#' # computation of estimators of EPOCE for the two models
#' epoce1 <- epoce(modLongi, time)
#' # (computation takes around 10 minutes)
#' epoce2 <- epoce(modTriv, time)
#' 
#' 
#' # computation of the difference
#' diff <- Diffepoce(epoce1, epoce2)
#' 
#' print(diff)
#' plot(diff)
#' }
#' 
#' 
Diffepoce <- function(epoce1, epoce2){

	if (!inherits(epoce1, "epoce")) stop("Diffepoce allows only arguments of classe 'epoce'")
	if (!inherits(epoce2, "epoce")) stop("Diffepoce allows only arguments of classe 'epoce'")  
  
  # !> ajout controle 12/2026 Hélène
  if (!isTRUE(all.equal(epoce1$pred.times,epoce2$pred.times)))
    stop("The two epoce objects should have the same prediction times")
  if (!identical(epoce1$new.data,epoce2$new.data))
    stop("The two epoce objects should use the same validation method")
  
  #!> ajout biv_surv 12/2026 Hélène
  is_biv1 <- isTRUE(epoce1$biv_surv)
  is_biv2 <- isTRUE(epoce2$biv_surv) 
  # Vérifier que les historiques sont compatibles
  if (is_biv1 || is_biv2) {
      if (!isTRUE(epoce1$comparable.biv) || !isTRUE(epoce2$comparable.biv)) {
        stop("Incompatible event histories for bivariate comparison")
      }
      fields <- c(
        "group",
        "terminal.time",
        "terminal.event",
        "nonterminal.time",
        "nonterminal.event",
        "at.risk"
      )
      for (field in fields) {  # Vérifier la présence des informations nécessaires
        if (is.null(epoce1[[field]]) || is.null(epoce2[[field]])) {
          stop("Missing subject histories in EPOCE objects")
        }
      }
      
      # Vérifier que les deux modèles utilisent les mêmes patients
      if (anyNA(epoce1$group) || anyNA(epoce2$group) ||
          anyDuplicated(epoce1$group) || anyDuplicated(epoce2$group) ||
          !setequal(epoce1$group, epoce2$group)) {
        stop("The two epoce objects should use the same subjects")
      }
     
      # Verification des dimensions avant realignement
      for (e in list(epoce1, epoce2)) {
        ns <- length(e$group)
        nt <- length(e$pred.times)
        if (!identical(dim(e$IndivContrib), c(ns, nt)) ||
            !identical(dim(e$at.risk), c(ns, nt)) ||
            anyNA(e$at.risk) || any(vapply(e[c("terminal.time", "terminal.event",
                  "nonterminal.time", "nonterminal.event")],length, integer(1)) != ns)) {
          stop("Incompatible subject histories or EPOCE dimensions")
        }
      }
      idx <- match(epoce1$group, epoce2$group) # Réaligner les patients du deuxième modèle sur l'ordre des patients du premier modèle
      epoce2$IndivContrib <- epoce2$IndivContrib[idx, , drop = FALSE]
      epoce2$at.risk <- epoce2$at.risk[idx, , drop = FALSE]
      
      for (field in setdiff(fields, "at.risk")) epoce2[[field]] <- epoce2[[field]][idx]
      
      # Vérifier l'égalité des historiques observés
      for (field in fields) {
        if (!isTRUE(all.equal(unname(epoce1[[field]]),unname(epoce2[[field]])))) stop(paste("The two epoce objects have different",field))
      }
    } else { # Conservation du contrôle historique pour la comparaison de deux modèles non bivariés
      if (!isTRUE(all.equal(epoce1$data, epoce2$data))) {
        stop("The two epoce objects should be derived from the same dataset")
      }
    }

#   avant :
# 	if (!(all.equal(epoce1$pred.times,epoce2$pred.times))) stop("The two epoce objects should have the same prediction times")
# 	if (!(all.equal(epoce1$data,epoce2$data))) stop("The two epoce objects should be derived from the same dataset")
  # fin ajout
  
	DEPOCE <- as.double(epoce1$cvpol)-as.double(epoce2$cvpol)
	if (epoce1$new.data==TRUE){
		DEPOCE <- as.double(epoce1$mpol)-as.double(epoce2$mpol)
	}
	
	#!> ajout biv_surv 12/2026 Hélène
	# diff <- epoce1$IndivContrib-epoce2$IndivContrib
	# Verification des dimensions et des valeurs numeriques
	if (!identical(dim(epoce1$IndivContrib),dim(epoce2$IndivContrib)) ||
	    any(!is.finite(c(epoce1$IndivContrib,epoce2$IndivContrib,DEPOCE))))
	  stop("Incompatible or invalid individual EPOCE contributions")
	diff <- epoce2$IndivContrib-epoce1$IndivContrib # Difference des pertes individuelles : -log(p1) - (-log(p2)) = log(p2) - log(p1)
	
	#!> ajout biv_surv 12/2026 Hélène
	if (is_biv1 || is_biv2) {
	  # Verification des ensembles de patients a risque
	  if (!identical(dim(epoce1$at.risk),dim(diff)) ||
	      !identical(dim(epoce2$at.risk),dim(diff)) ||
	      !isTRUE(all.equal(as.numeric(colSums(epoce1$at.risk)),as.numeric(epoce1$AtRisk))) ||
	      !isTRUE(all.equal(as.numeric(colSums(epoce2$at.risk)),as.numeric(epoce2$AtRisk))))
	    stop("Inconsistent bivariate EPOCE risk sets")
	  
	  diff[!epoce1$at.risk] <- 0 # Exclusion des patients qui ne sont plus a risque
	  n <- colSums(epoce1$at.risk) # Nombre reel de patients a risque
	} else { # Conservation du calcul historique
	  if (!isTRUE(all.equal(epoce1$AtRisk,epoce2$AtRisk)))
	    stop("The two epoce objects should have the same numbers of subjects at risk")
	  n <- as.numeric(epoce1$AtRisk)
	}
	if (any(n<=0)) stop("No subjects at risk at one or more prediction times")
	
	DMPOL <- colSums(diff)/n	# Difference moyenne des MPOL
	omega <- pmax(0,colSums(diff^2)/n-DMPOL^2)/n	# Variance de la difference moyenne
	#avant:
	# Décompte des contributions non nulles au lieu des individus à risque, alors qu'une log-contribution égale à zéro peut être valide.
	# diff_sq <- (epoce1$IndivContrib-epoce2$IndivContrib)^2
	# DMPOL <- apply(diff,FUN=sum,MARGIN=2)/apply(epoce1$IndivContrib!=0,FUN=sum,MARGIN=2)
	# omega <- (apply(diff_sq,FUN=sum,MARGIN=2)/apply(epoce1$IndivContrib!=0,FUN=sum,MARGIN=2)) - (DMPOL)^2
	# omega <- omega/apply(epoce1$IndivContrib!=0,FUN=sum,MARGIN=2)
	
	TIinf <- as.vector(DEPOCE) - qnorm(0.975) * sqrt(omega)
	TIsup <- as.vector(DEPOCE) + qnorm(0.975) * sqrt(omega)

	out <- NULL
	out$new.data <- epoce1$new.data
	out$pred.times <- epoce1$pred.times
	out$DEPOCE <- DEPOCE
	out$TIinf <- TIinf
	out$TIsup <- TIsup
	out$biv_surv <- is_biv1 && is_biv2 #!> ajout biv_surv 12/2026 Hélène
	out$mixed.comparison <- xor(is_biv1, is_biv2) #!> ajout biv_surv 12/2026 Hélène
	class(out) <- c("Diffepoce")
	out
}
