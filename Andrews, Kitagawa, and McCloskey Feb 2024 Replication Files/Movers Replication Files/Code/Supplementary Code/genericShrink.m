function [allShrunkValues, shrinkageFactor] = genericShrink(estimates, weights, variance)
            weights = weights./sum(weights);
            covEstweights = (cov(estimates, weights./mean(weights)));
            priorMean = estimates * weights - covEstweights(2,1);
            % Note that we need to update prior mean by the
            % information implied by the draw of variance.
            covVarEst = cov(variance, estimates);
            regXY = (covVarEst(2,1))/var(variance);
            priorVar = maximumLikelihoodEstVar(priorMean, estimates', variance, regXY);
            priorMeanGivenNoiseVar = priorMean + regXY * (variance - mean(variance));
            shrinkageFactor = priorVar./(priorVar + variance);
            allShrunkValues = priorMeanGivenNoiseVar + shrinkageFactor .* (estimates'-priorMeanGivenNoiseVar);
end