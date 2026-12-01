\name{pmonitor}
\alias{pmonitor}
\title{plot the change of VC across iterations}
\description{Plot covariance parameters on the native model scale across
iterations, using the same reporting callbacks as \code{covParNative}.
}
\usage{
pmonitor(object, \dots)
}
\arguments{
 \item{object}{model object of class \code{"mmes"}}
 \item{\dots}{Further arguments to be passed to the plot function.}
}
\value{
  vector of plot
 }
\details{
The plot uses \code{object$monitorNative}. Its rows follow the order of
\code{object$covParNative}; native reporting may change the number of rows
relative to \code{object$monitor}. The original \code{monitor} matrix retains
parameters in reported coordinates. For older fitted objects without
\code{monitorNative}, native values are computed from \code{monitor} using
the fitted covariance descriptors.
}
\author{Giovanny Covarrubias}
\examples{
data(DT_yatesoats, package="enhancer")
DT <- DT_yatesoats
head(DT)
m3 <- mmes(fixed=Y ~ V + N + V:N,
           random = ~ B + B:MP,
           rcov=~units,
           data = DT)
pmonitor(m3)
}
\seealso{\code{\link{plot}}, \code{\link{mmes}}}
\keyword{models}

