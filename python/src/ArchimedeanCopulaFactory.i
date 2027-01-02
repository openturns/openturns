// SWIG file ArchimedeanCopulaFactory.i

%{
#include "openturns/ArchimedeanCopulaFactory.hxx"
%}

%include ArchimedeanCopulaFactory_doc.i

%copyctor OT::ArchimedeanCopulaFactory;

%warnfilter(325) OT::ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation;
%warnfilter(325) OT::ArchimedeanCopulaFactory::MeanLogLikelihoodGradient;

%include openturns/ArchimedeanCopulaFactory.hxx
