function bootstrap_draws = KS_bootstrap(W,variance,eta,sims)
rng(1)
bootstrap_draws=zeros(sims,1);
for k=1:sims
    draw=randn(length(variance),1);
    estimates=draw.*(variance+eta(end)^2).^0.5+W*eta(1:end-1);
    
    %Calculate starting parameter value
    beta=(W'*W)^-1*W'*estimates;
    resid = estimates - W*beta;
    omega= max(mean(resid.^2)-mean(variance),0).^0.5;
    eta_init=[beta;omega];
    
    obj=@(eta) KS_objective(estimates,W,variance,eta);
    %etahat=fminsearch(obj,eta_init);
    etahat=eta_init;
    
    bootstrap_draws(k,1)=obj(etahat);
end
end

