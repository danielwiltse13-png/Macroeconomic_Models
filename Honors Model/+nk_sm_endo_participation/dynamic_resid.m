function [residual, T_order, T] = dynamic_resid(y, x, params, steady_state, T_order, T)
if nargin < 6
    T_order = -1;
    T = NaN(9, 1);
end
[T_order, T] = nk_sm_endo_participation.dynamic_resid_tt(y, x, params, steady_state, T_order, T);
residual = NaN(29, 1);
    residual(1) = (1) - (y(37)*y(35)/y(68));
    residual(2) = (y(37)) - (params(3)*(y(33)/y(62))^params(5));
    residual(3) = (y(55)) - (T(1)/T(2));
    residual(4) = ((y(55)*params(23)-params(13))*(1-y(46))/y(46)) - (y(37)*(1-params(6))*(params(23)*y(84)-params(13))*(1-y(75))/y(75)+y(48)-y(55));
    residual(5) = (y(53)) - (params(2)*(1-y(34)-params(23)*y(44)));
    residual(6) = (y(48)) - ((1-params(17))*(params(13)+y(55)*(1-params(23)))+params(17)*(T(3)*y(30)+y(37)*(1-params(6))*y(76)*(1-y(60))*params(9)));
    residual(7) = (y(32)) - (y(34)*y(30)*T(4));
    residual(8) = (y(50)) - ((1-params(10))*y(51)^(-params(8))+T(5)*y(21));
    residual(9) = (y(51)) - (params(8)/(params(8)-1)*y(41)/y(42));
    residual(10) = (y(41)) - (T(3)*y(32)+y(37)*params(10)*T(6)*y(70));
    residual(11) = (y(42)) - (y(32)+y(37)*params(10)*T(7)*y(71));
    residual(12) = (1) - ((1-params(10))*y(51)^(1-params(8))+params(10)*y(39)^(params(8)-1));
    residual(13) = (params(9)*(1-y(31))/y(45)) - (T(3)*y(30)-y(48)+y(37)*(1-params(6))*(1-y(60))*params(9)/y(74));
    residual(14) = (y(35)) - (T(8)*T(9));
    residual(15) = (y(40)) - ((steady_state(11))*(y(36)/(steady_state(7)))^params(11));
    residual(16) = (y(40)+y(36)) - (params(9)*y(31)*y(38)+y(6)*y(7)/y(39)+params(13)*y(44)+y(54));
    residual(17) = (y(32)) - (y(54)+y(33)+params(9)*y(38));
    residual(18) = (y(43)) - (y(52)-(1-params(6))*y(5));
    residual(19) = (y(44)) - (y(52)-y(34));
    residual(20) = (y(34)) - ((1-params(6))*y(5)+y(45)*y(38));
    residual(21) = (y(45)) - (params(7)*(y(43)/y(38))^params(16));
    residual(22) = (y(46)) - (params(7)*(y(38)/y(43))^(1-params(16)));
    residual(23) = (y(47)) - (y(38)/y(43));
    residual(24) = (log(y(30))) - (params(19)*log(y(1))+params(15)*x(1));
    residual(25) = (y(31)) - (params(18)*y(2)+(1-params(18))*params(26)+params(20)*x(3));
    residual(26) = (log(y(54))) - (params(25)*log(y(25))+(1-params(25))*log((steady_state(25)))+params(24)*x(2));
    residual(27) = (y(56)) - (y(40)-params(9)*y(31)*y(38)-params(13)*y(44)-y(54));
    residual(28) = (y(57)) - (params(13)*y(44));
    residual(29) = (y(58)) - (params(9)*y(31)*y(38));
end
