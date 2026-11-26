####  Expand a vector into matrix (columns as the original vector)
vec2mat <- function(vec, n_times){
  return(matrix(rep(vec, n_times), ncol=n_times, byrow=FALSE))
}


####  Monte Carlo integration functions
monte_carlo_int_NB <- function(dat, mu, gamma, phi, gene.subset.n){
  weights <- pos_res <- list()
  for(i in 1:nrow(dat)){
    m <- mu[-i,!is.na(dat[i,])]
    x <- dat[i,!is.na(dat[i,])]
    gamma_sub <- gamma[-i]
    phi_sub <- phi[-i]
    
    # take a subset of genes to do integration - save time
    if(!is.null(gene.subset.n) & is.numeric(gene.subset.n) & length(gene.subset.n)==1){
      if(i==1){cat(sprintf("Using %s random genes for Monte Carlo integration\n", gene.subset.n))}
      mcint_ind <- sample(1:(nrow(dat)-1), gene.subset.n, replace=FALSE)
      m <- m[mcint_ind, ]; gamma_sub <- gamma_sub[mcint_ind]; phi_sub <- phi_sub[mcint_ind]
      G_sub <- gene.subset.n
    }else{
      if(i==1){cat("Using all genes for Monte Carlo integration; the function runs very slow for large number of genes\n")}
      G_sub <- nrow(dat)-1
    }
    
    #LH <- sapply(1:G_sub, function(j){sum(log2(dnbinom(x, mu=m[j,], size=1/phi_sub[j])+1))})  
    LH <- sapply(1:G_sub, function(j){prod(dnbinom(x, mu=m[j,], size=1/phi_sub[j]))})
    LH[is.nan(LH)]=0; 
    if(sum(LH)==0 | is.na(sum(LH))){
      pos_res[[i]] <- c(gamma.star=as.numeric(gamma[i]), phi.star=as.numeric(phi[i]))
    }else{
      pos_res[[i]] <- c(gamma.star=sum(gamma_sub*LH)/sum(LH), phi.star=sum(phi_sub*LH)/sum(LH))
    }
    
    weights[[i]] <- as.matrix(LH/sum(LH))
  }
  pos_res <- do.call(rbind, pos_res)
  weights <- do.call(cbind, weights)
  res <- list(gamma_star=pos_res[, "gamma.star"], phi_star=pos_res[, "phi.star"], weights=weights)	
  return(res)
} 


####  Match quantiles
match_quantiles <- function(counts_sub, old_mu, old_phi, new_mu, new_phi){
  new_counts_sub <- matrix(NA, nrow=nrow(counts_sub), ncol=ncol(counts_sub))
  n_nonfinite <- 0L
  n_exceed_intmax <- 0L
  max_exceed <- 0
  max_int <- as.numeric(.Machine$integer.max)
  for(a in 1:nrow(counts_sub)){
    for(b in 1:ncol(counts_sub)){
      if(counts_sub[a, b] <= 1){
        new_counts_sub[a,b] <- counts_sub[a, b]
      }else if(!is.finite(old_mu[a, b]) || old_mu[a, b] < 0 || !is.finite(old_phi[a]) || old_phi[a] <= 0){
        new_counts_sub[a,b] <- counts_sub[a, b]
        n_nonfinite <- n_nonfinite + 1L
      }else{
        tmp_p <- pnbinom(counts_sub[a, b]-1, mu=old_mu[a, b], size=1/old_phi[a])
        if(abs(tmp_p-1)<1e-4){
          new_counts_sub[a,b] <- counts_sub[a, b]  
          # for outlier count, if p==1, will return Inf values -> use original count instead
        }else if(!is.finite(new_mu[a, b]) || new_mu[a, b] < 0 || !is.finite(new_phi[a]) || new_phi[a] <= 0){
          new_counts_sub[a,b] <- counts_sub[a, b]
          n_nonfinite <- n_nonfinite + 1L
        }else{
          mapped <- 1+qnbinom(tmp_p, mu=new_mu[a, b], size=1/new_phi[a])
          if(!is.finite(mapped)){
            new_counts_sub[a,b] <- counts_sub[a, b]
            n_nonfinite <- n_nonfinite + 1L
          }else{
            new_counts_sub[a,b] <- mapped
            if(counts_sub[a, b] <= max_int && mapped > max_int){
              n_exceed_intmax <- n_exceed_intmax + 1L
              if(mapped > max_exceed) max_exceed <- mapped
            }
          }
        }
      }
    }
  }
  if(n_nonfinite > 0L){
    warning(sprintf("ComBat_seq: %d quantile-mapped count(s) were non-finite (Inf/NaN); original counts were retained for those entries.",
                    n_nonfinite), call. = FALSE)
  }
  if(n_exceed_intmax > 0L){
    warning(sprintf("ComBat_seq: %d in-range input count(s) mapped to finite double value(s) exceeding 32-bit INT_MAX (%d; max = %.3g) during quantile mapping; check for sparse batch/covariate GLM extrapolation, as downstream 32-bit integer coercion (as.integer()) will turn these entries into NA.",
                    n_exceed_intmax, .Machine$integer.max, max_exceed), call. = FALSE)
  }
  return(new_counts_sub)
}



mapDisp <- function(old_mu, new_mu, old_phi, divider){
  new_phi <- matrix(NA, nrow=nrow(old_mu), ncol=ncol(old_mu))
  for(a in 1:nrow(old_mu)){
    for(b in 1:ncol(old_mu)){
      old_var <- old_mu[a, b] + old_mu[a, b]^2 * old_phi[a, b]
      new_var <- old_var / (divider[a, b]^2)
      new_phi[a, b] <- (new_var - new_mu[a, b]) / (new_mu[a, b]^2)
    }
  }
  return(new_phi)
}
