function [y, T, residual, g1] = static_4(y, x, params, sparse_rowval, sparse_colval, sparse_colptr, T)
residual=NaN(1, 1);
  T(2)=log(y(25));
  residual(1)=(T(2))-(T(2)*params(24)+(1-params(24))*log((y(25)))+params(23)*x(2));
if nargout > 3
    g1_v = NaN(1, 1);
g1_v(1)=1/y(25)-(params(24)*1/y(25)+(1-params(24))*1/(y(25)));
    g1 = sparse(sparse_rowval, sparse_colval, g1_v, 1, 1);
end
end
