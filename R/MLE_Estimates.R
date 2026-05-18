#' Title
#'
#' @param Y A matrix of count data.
#'
#' @returns The maximum likelihood estimates of:
#'
#' pi - the proportional mean of the DM distribution
#'
#' sigma - the dispersion parameter
#'
#' The output also gives the negative log-likelihood value, AIC, and BIC.
#'
#' @export
#'
#' @examples # Y is a MATRIX containing INTEGER values, where the columns represent variables and the rows observations.
#' DM.fit(Y)
DM.fit=function(Y){

  sjj.calc=function(y){

    N=length(y)
    y.mean=mean(y)

    sjj=c()
    for(ii in 1:N){
      sjj=append(sjj, (y[ii]-y.mean)^2 )
    }
    sjj=(1/(N-1)) * sum(sjj)

    return(sjj)

  }

  DM.init=function(Y){

    D=ncol(Y)

    sjj=c()
    for(jj in 1:D){
      sjj=append(sjj,sjj.calc(Y[,jj]))
    }

    Y.mean=colMeans(Y)
    YP.mean=mean(rowSums(Y))
    wjj=c()
    for(jj in 1:D){
      wjj=append(wjj, ( Y.mean[jj] * (YP.mean - Y.mean[jj]) ) / ( YP.mean ) )
    }

    c.hat=sum(sjj)/sum(wjj)

    a.hat=(Y.mean/YP.mean) * ( (YP.mean - c.hat)/(c.hat - 1) )

    b.hat=log(a.hat)

    return(b.hat)

  }

  M2=function(b,D){

    a=exp(b)

    P=a/sum(a)
    g=1/sum(a)

    return(c(P[1:(D-1)],g))

  }

  D=ncol(Y)

  b=DM.init(Y)

  LL.DM=function(b){return(-sum(MGLM::ddirmn(Y,exp(b))))}

  mle=nlm(LL.DM,b)$estimate

  AIC=2*LL.DM(mle)+2*(D)
  BIC=2*LL.DM(mle)+(D)*log(nrow(Y))

  mle.M2=M2(mle,D)

  out.list=list(pi=mle.M2[1:(D-1)],
                sigma=mle.M2[D],
                LL=LL.DM(mle),
                AIC=AIC,
                BIC=BIC)

  return(out.list)

}


#' Title
#'
#' @param Y A matrix of count data.
#'
#' @returns The maximum likelihood estimates of:
#'
#' pi - the proportional mean of the DM distribution
#'
#' sigma - the dispersion parameter
#'
#' eta - the inflation parameter in the contamination
#'
#' delta - the proportion of observations belonging to the contaminant component
#'
#' The output also gives the negative log-likelihood value, AIC, BIC,
#' and a matrix containing the Bayesian probabilities
#' of an observation being either part of the reference component or contaminant component.
#'
#'
#'
#' @export
#'
#' @examples # Y is a MATRIX containing INTEGER values, where the columns represent variables and the rows observations.
#' CDM.fit(Y)
CDM.fit=function(Y){

  sjj.calc=function(y){

    N=length(y)
    y.mean=mean(y)

    sjj=c()
    for(ii in 1:N){
      sjj=append(sjj, (y[ii]-y.mean)^2 )
    }
    sjj=(1/(N-1)) * sum(sjj)

    return(sjj)

  }

  DM.init=function(Y){

    D=ncol(Y)

    sjj=c()
    for(jj in 1:D){
      sjj=append(sjj,sjj.calc(Y[,jj]))
    }

    Y.mean=colMeans(Y)
    YP.mean=mean(rowSums(Y))
    wjj=c()
    for(jj in 1:D){
      wjj=append(wjj, ( Y.mean[jj] * (YP.mean - Y.mean[jj]) ) / ( YP.mean ) )
    }

    c.hat=sum(sjj)/sum(wjj)

    a.hat=(Y.mean/YP.mean) * ( (YP.mean - c.hat)/(c.hat - 1) )

    b.hat=log(a.hat)

    return(b.hat)

  }

  fCDM.Reference=function(Y,b,D){

    a=exp(b[1:D])

    noncontam=exp(MGLM::ddirmn(Y,a))

    return(noncontam)

  }

  fCDM.Contaminant=function(Y,b,D){

    eta=exp(b[D+1])/(1+exp(b[D+1]))

    a.con=exp(b[1:D])*eta

    contam=exp(MGLM::ddirmn(Y,a.con))

    return(contam)

  }

  bmat=function(Y,b,D){

    N=nrow(Y)
    p.c=exp(b[D+2])/(1+exp(b[D+2]))

    bmat=matrix(0,nrow=N,ncol=2)

    bmat[,1]=(1-p.c)*fCDM.Reference(Y,b,D)
    bmat[,2]=p.c*fCDM.Contaminant(Y,b,D)

    bmat=bmat/rowSums(bmat)

    return(bmat)

  }

  M2.C=function(b,D){

    a=exp(b)

    P=a/sum(a)
    g=1/sum(a)

    eta=exp(b[D+1])/(1+exp(b[D+1]))

    eta=1/eta

    p.c=exp(b[D+2])/(1+exp(b[D+2]))

    return(c(P[1:(D-1)],g,eta,p.c))

  }

  D=ncol(Y)

  b=DM.init(Y)
  b=append(b,c(3,-3))

  LL.CDM=function(b){

    eta=exp(b[D+1])/(1+exp(b[D+1]))
    p.c=exp(b[D+2])/(1+exp(b[D+2]))

    a=exp(b[1:D])
    a.con=exp(b[1:D])*eta

    LL.uncontaminated=exp(MGLM::ddirmn(Y,a))
    LL.contaminated=exp(MGLM::ddirmn(Y,a.con))

    LL=log( (1-p.c)*LL.uncontaminated + p.c*LL.contaminated )

    return(-sum(LL))

  }

  mle=nlm(LL.CDM,b)$estimate

  bmat=bmat(Y,mle,D)

  mle.M2=M2.C(mle,D)

  AIC=2*LL.CDM(mle)+2*(D+2)
  BIC=2*LL.CDM(mle)+(D+2)*log(nrow(Y))

  out.list=list(pi=mle.M2[1:(D-1)],
                sigma=mle.M2[D],
                eta=mle.M2[D+1],
                delta=mle.M2[D+2],
                LL=LL.CDM(mle),
                AIC=AIC,
                BIC=BIC,
                Probability.Posterior=bmat)

  return(out.list)

}

#' Title
#'
#' @param y Vector of count data.
#' @param pi Vector of real numbers that are positive and sum to less than 1.
#' (Proportional mean of the DM distribution)
#' @param sigma Positive real number. (Dispersion parameter of the DM distribution)
#'
#' @returns The probability of the observation, y, occurring given the parameter values of pi and sigma.
#' @export
#'
#' @examples y=c(10, 10, 10)
#' DM.PMF(y,pi=c(0.33,0.33),sigma=0.05)
DM.PMF=function(y,pi,sigma){

  pi=append(pi,1-sum(pi))

  a=pi/sigma

  log.PMF=MGLM::ddirmn(Y=y,alpha=a)
  PMF=exp(log.PMF)

  return(PMF)

}

#' Title
#'
#' @param y Vector of count data.
#' @param pi Vector of real numbers that are positive and sum to less than one.
#' (Proportional mean of the DM distribution)
#' @param sigma Positive real number. (Dispersion parameter of the DM distribution)
#' @param eta Positive real number greater than 1.
#' @param delta Real number between 0 and 1. In simple terms, the proportion of observations being an outlier.
#'
#' @returns PMF.value - The probability of the observation, y, occurring given the parameter values of pi ,sigma, eta, and delta.
#'
#' prob.outlier - probability of an observation being an outlier given the parameter values.
#' @export
#'
#' @examples y=c(10, 10, 10)
#' CDM.PMF(y,pi=c(0.33,0.33),sigma=0.05,eta=2,delta=0.1)
CDM.PMF=function(y,pi,sigma,eta,delta){

  pi=append(pi,1-sum(pi))

  a.reference=pi/sigma
  a.contaminated=pi/(sigma*eta)

  log.PMF.reference=MGLM::ddirmn(Y=y,alpha=a.reference)
  log.PMF.contaminated=MGLM::ddirmn(Y=y,alpha=a.contaminated)

  PMF.reference=exp(log.PMF.reference)
  PMF.contaminated=exp(log.PMF.contaminated)

  PMF=delta*PMF.contaminated + (1-delta)*PMF.reference

  prob.outlier=(delta*PMF.contaminated)*PMF

  out.list=list(PMF.value=PMF,
                probability.outlier=prob.outlier)

  return(out.list)

}











































