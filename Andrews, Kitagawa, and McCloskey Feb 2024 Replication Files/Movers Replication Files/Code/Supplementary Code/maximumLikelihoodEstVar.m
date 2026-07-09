function [mleVariance] = maximumLikelihoodEstVar(priorMean, estimates, variance, regXVar)
    varList = [0:1000] .* std(estimates)^2 ./ 1000;
    for var = varList
        
    end
    logLikelihood = sum(log(normpdf(estimates, priorMean + regXVar * variance, sqrt(varList + variance))));
    [~,index] = max(logLikelihood);
    mleVariance = varList(index);
end