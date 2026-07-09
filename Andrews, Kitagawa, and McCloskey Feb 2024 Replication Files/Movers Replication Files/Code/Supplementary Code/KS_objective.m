function KS_val = KS_objective(estimates,W,variance,eta)
%Calculates KS statistic for testing EB normal approximation
A=(estimates-W*eta(1:end-1,1))./(variance+eta(end).^2).^0.5;

[test p KS_val]=kstest(A);
end

