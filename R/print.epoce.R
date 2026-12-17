##' @export
print.epoce <- function(x, digits = 3, ...)
{
        if(!inherits(x, "epoce")){
                stop("The object x must be a class epoce.")
        }else{
#               if (!is.null(cl <- x$call)){
#                       cat("Call:\n")
#                       dput(cl)
#                       cat("\n")
#               }
          
                # !> ajout biv_surv 12/2026 Hélène
                if (isTRUE(x$biv_surv)) {
                  
                  cat("Bivariate joint survival model\n")
                  
                  cat("Association parameter fixed at 1\n\n")
                }
          
                if (x$new.data){
                        out <- matrix(x$mpol,nrow=1,ncol=length(x$pred.times),byrow=TRUE)
                        rownames(out) <- c("mpol")
                }else{
                        out <- matrix(c(x$mpol,x$cvpol),nrow=2,ncol=length(x$pred.times),byrow=TRUE)
                        rownames(out) <- c("mpol","cvpol")
                }
                colnames(out) <- round(x$pred.times,3)
                print(out)
        }
}

