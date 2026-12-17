##' @export

print.predJoint <- function(x, digits = 3, ...) 
{
  
  is_biv <- isTRUE(x$biv_surv) # !> ajout biv_surv 12/2026 Hélène

# 	cl <- x$call
# 	if (!is.null(cl)){
# 		cat("\n")
# 		cat("--------- Model ---------\n")
# 		dput(cl)
# 		cat("\n")
# 	}
	if(!inherits(x, "predJoint")){
		stop("The object x must be a class predJoint.")
	}else{
		if (!is.null(cl <- x$call)){
			cat("Call:\n")
			dput(cl)
			cat("\n")
		}
		if (!x$intcens) {
			if ((x$event == 1) || (x$event == 3)){
				cat("\n")
			  cat(  #!> ajout biv_surv 12/2026 Hélène
			    if (is_biv) {
			      "Prediction of a first non-terminal event given the history of the patient\n"
			    } else {
			      "Prediction of a new recurrent event given the history of the patient\n"
			    }
			  )
				cat("---------------------------------------------------------------------\n")
				#cat("--------- Prediction 1 (exactly j recurrences) ---------\n")
				cat("\n")
				print(x$pred1_rec,row.names=F,digits=digits)
				cat("\n")
				cat("\n")			
			}
						
			if ((x$event == 1) || (x$event == 2)){
				cat("Prediction of a terminal event given the history of the patient\n")
				cat("---------------------------------------------------------------------\n")
				cat("\n")
				if (!is_biv) { #!> ajout biv_surv 12/2026 Hélène
				  cat("--------- Prediction 1 (exactly j recurrences) ---------\n")
				  cat("\n")
				  print(x$pred1,row.names=F,digits=digits)
				  cat("\n")
				}
				
				cat(if (is_biv) { #!> ajout biv_surv 12/2026 Hélène
				  "--------- Prediction 2 (non-terminal event history) ---------\n"
				} else {
				  "--------- Prediction 2 (at least j recurrences) ---------\n"
				})
				cat("\n")
				print(x$pred2,row.names=F,digits=digits)
				
				cat("\n")
				cat(#!> ajout biv_surv 12/2026 Hélène
				  if (is_biv) {
				    "--------- Prediction 3 (ignoring non-terminal event history) ---------\n"
				  } else {
				    "--------- Prediction 3 (only parameters) ---------\n"
				  }
				)
				cat("\n")
				print(x$pred3,row.names=F,digits=digits)
			}
			
		}else{
			cat("\n")
			cat("--------- Prediction  ---------\n")
			cat("\n")
			print(x$pred2,row.names=F,digits=digits)
		}
	}
}

