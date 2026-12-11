function [y, T] = dynamic_2(y, x, params, steady_state, sparse_rowval, sparse_colval, sparse_colptr, T)
  y(31)=params(17)*y(2)+(1-params(17))*params(25)+params(19)*x(3);
end
