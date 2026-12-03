function [ratio,reference] = lab11_long_box(h)
% Compare the box energy against the continuous sheet reference.
source = lab11_sheet(h,1,56,round(5*h));
opts = struct('box',[3 3 h/2+3], 'N',[36 36 round(2*(h+6))]);
formula = em.const.mu0()*400*pi/h;
ratio = em.derive.inductance(source,opts)/formula;
reference = lab11_sheet_reference(h)/formula;
end
