function q=linear_quantile(x,p)
% Linear interpolation of the empirical sorted values (type-7 quantile).
% Base MATLAB; no Statistics Toolbox required.
x=sort(x(:));assert(~isempty(x)&&all(isfinite(x))&&all(p>=0&p<=1));
a=1+(numel(x)-1)*p;lo=floor(a);hi=ceil(a);u=reshape(x(lo),size(a));v=reshape(x(hi),size(a));q=u+(a-lo).*(v-u);
end
