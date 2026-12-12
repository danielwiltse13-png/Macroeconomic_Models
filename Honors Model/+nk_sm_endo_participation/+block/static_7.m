function [y, T] = static_7(y, x, params, sparse_rowval, sparse_colval, sparse_colptr, T)
  y(29)=y(2)*params(9)*y(9);
  y(28)=params(13)*y(15);
  y(27)=y(11)-y(2)*params(9)*y(9)-params(13)*y(15)-y(25);
end
