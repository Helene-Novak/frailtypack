##' @export
print.Diffepoce <- function(x, digits = 3, ...) 
{
	if(!inherits(x, "Diffepoce")){
		stop("The object x must be a class Diffepoce.")
	}else{
# 		if (!is.null(cl <- x$call)){
# 			cat("Call:\n")
# 			dput(cl)
# 			cat("\n")
# 		}
	  # !> ajout biv_surv 12/2026 Hélène - Identification du type de comparaison
	  if (isTRUE(x$mixed.comparison)) {
	    cat("Comparison between a standard joint frailty model",
	        "and a bivariate joint survival model\n\n")
	  } else if (isTRUE(x$biv_surv)) {
	    cat("Comparison between two bivariate joint survival models\n\n")
	  }
	  
		out <- cbind(x$pred.times,x$DEPOCE,x$TIinf,x$TIsup)
		rownames(out) <- rep(" ", length(out[,1]))
		if (x$new.data) colnames(out) <- c("pred.times","Diff MPOL","95%TIinf","95%TIsup")
		else colnames(out) <- c("pred.times","Diff CVPOL","95%TIinf","95%TIsup")
		print(out)
	}
}

