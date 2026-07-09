function [pred, resid, beta, yInt] = predAndResid(x, y, weight)
% Returns predicted values, residuals, beta and intercept of outcomes
% variables for a given vector of outcomes variables, a given vector of
% covariates and a known covariance matrix.
    xAverage = mean(x);
    demeanedX = x - xAverage;

    yAverage = mean(y);
    demeanedY = y - yAverage;

    [beta] = lscov(demeanedX, demeanedY, weight);
    pred = x * beta + yAverage - xAverage * beta;
    resid = y - pred;
    yInt = yAverage - xAverage * beta;
end
