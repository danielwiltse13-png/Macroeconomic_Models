function [y, T, residual, g1] = dynamic_3(y, x, params, steady_state, sparse_rowval, sparse_colval, sparse_colptr, T)
residual=NaN(1, 1);
  residual(1)=(log(y(54)))-(params(25)*log(y(25))+(1-params(25))*log((steady_state(25)))+params(24)*x(2));
if nargout > 3
    g1_v = NaN(1, 1);
g1_v(1)=1/y(54);
    g1 = sparse(sparse_rowval, sparse_colval, g1_v, 1, 1);
end
end
