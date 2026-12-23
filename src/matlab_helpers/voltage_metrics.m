function m=voltage_metrics(observed,predicted,mask)
% Positive residual is predicted minus observed. NRMSE uses measured span.
e=predicted(mask)-observed(mask);
span=max(observed(mask))-min(observed(mask));
m=struct('n',numel(e),'rmse',sqrt(mean(e.^2)),'mae',mean(abs(e)),...
    'bias',mean(e),'max_error',max(abs(e)),'nrmse',100*sqrt(mean(e.^2))/span);
end
