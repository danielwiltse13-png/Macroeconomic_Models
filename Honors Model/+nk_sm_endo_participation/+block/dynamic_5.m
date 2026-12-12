function [y, T, residual, g1] = dynamic_5(y, x, params, steady_state, sparse_rowval, sparse_colval, sparse_colptr, T)
residual=NaN(2, 1);
  residual(1)=(y(40)+y(36))-(params(9)*y(31)*y(38)+y(6)*y(7)/y(39)+params(13)*y(44)+y(54));
  residual(2)=(y(40))-((steady_state(11))*(y(36)/(steady_state(7)))^params(11));
if nargout > 3
    g1_v = NaN(4, 1);
g1_v(1)=1;
g1_v(2)=1;
g1_v(3)=1;
g1_v(4)=(-((steady_state(11))*1/(steady_state(7))*getPowerDeriv(y(36)/(steady_state(7)),params(11),1)));
    g1 = sparse(sparse_rowval, sparse_colval, g1_v, 2, 2);
end
end
