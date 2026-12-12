function [y, T] = dynamic_2(y, x, params, steady_state, sparse_rowval, sparse_colval, sparse_colptr, T)
  y(31)=params(18)*y(2)+(1-params(18))*params(26)+params(20)*x(3);
end
