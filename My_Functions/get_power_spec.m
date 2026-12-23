function [f_out,P_f]=get_power_spec(C,EM,r_rel,v_rel_t,r_obs)

P_f=zeros(1,fix(EM.Nt/2));
phase_t=zeros(1,EM.Nt);
func_int=zeros(3,EM.Nt);
dt=EM.t_arr(3)-EM.t_arr(2);
f=linspace(-1/(2*dt),1/(2*dt),length(EM.t_arr));
f_out=f(fix(length(f)/2)+1:end);


coe_c=C.e^2/(16*pi^2*C.eps0*C.c);


for i_iter=1:(EM.Nt-1)
r_rel_t=[r_rel{1}(i_iter),r_rel{2}(i_iter),r_rel{3}(i_iter)];
R=sqrt(sum((r_obs-r_rel_t).^2));
n=(r_obs-r_rel_t)./R;

b=[v_rel_t{1}(i_iter),v_rel_t{2}(i_iter),v_rel_t{3}(i_iter)]./C.c;

phase_t(i_iter)=1i*(EM.t_arr(i_iter)-dot(n,r_rel_t)./C.c);
temp=cross(n,b);
func_int(:,i_iter)=cross(n,temp);

end


for f_iter=1:(fix(length(f)/2))
  
f_i=f(fix(length(f)/2)+f_iter);
P_t=func_int.*exp((2*pi*f_i).*phase_t);
temp=sum(P_t,2).*dt;

P_f(f_iter)=coe_c*sum(abs((2*pi*f_i).*temp).^2);
end
% 
% figure
% plot((f_out)/(om0/2/pi),P_f)
% yscale('log')
% xlim([0,80])
end