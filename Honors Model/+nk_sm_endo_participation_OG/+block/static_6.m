function [y, T, residual, g1] = static_6(y, x, params, sparse_rowval, sparse_colval, sparse_colptr, T)
residual=NaN(2, 1);
  T(17)=(y(7)/(y(7)))^params(10);
  residual(1)=(y(11))-((y(11))*T(17));
  residual(2)=(y(11)+y(7))-(y(2)*params(8)*y(9)+y(6)*y(7)/y(10)+params(12)*y(15)+y(25));
if nargout > 3
    g1_v = NaN(4, 1);
g1_v(1)=1-T(17);
g1_v(2)=1;
g1_v(3)=(-((y(11))*((y(7))-y(7))/((y(7))*(y(7)))*getPowerDeriv(y(7)/(y(7)),params(10),1)));
g1_v(4)=1-y(6)*1/y(10);
    g1 = sparse(sparse_rowval, sparse_colval, g1_v, 2, 2);
end
end
