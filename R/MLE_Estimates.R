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
                Bayesian_Prob_Matrix=bmat)

  return(out.list)

}





