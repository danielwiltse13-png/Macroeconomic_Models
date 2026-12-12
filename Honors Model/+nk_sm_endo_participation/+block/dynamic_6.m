function [y, T] = dynamic_6(y, x, params, steady_state, sparse_rowval, sparse_colval, sparse_colptr, T)
  y(58)=params(9)*y(31)*y(38);
  y(57)=params(13)*y(44);
  y(56)=y(40)-params(9)*y(31)*y(38)-params(13)*y(44)-y(54);
end
