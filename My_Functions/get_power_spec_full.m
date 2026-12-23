function [f_range,P_f]=get_power_spec_full(C,EM,r_rel,v_rel_t,r_obs)


dt=EM.t_arr(3)-EM.t_arr(2);
f=linspace(-1/(2*dt),1/(2*dt),length(EM.t_arr));
f_half=f(fix(length(f)/2):end);
%200th harmonic order
N_end=sum(f_half<(70*EM.OM_eff/2/pi));
f_range=f_half(1:N_end);

P_t=zeros(3,length(f_range));
coe_c=C.e^2/(16*pi^2*C.eps0*C.c);



r_rel_t=[r_rel{1};r_rel{2};r_rel{3}];
R=sqrt(sum((r_obs'-r_rel_t).^2,1));
n=(r_obs'-r_rel_t)./R;
b=[v_rel_t{1};v_rel_t{2};v_rel_t{3}]./C.c;
b_dot=(b(:,2:end)-b(:,1:end-1))./dt;
b_dot(1:3,length(b))=b_dot(:,length(b)-1);
K=1-sum(n.*b,1);
phase_t=1i*(EM.t_arr-sum(n.*r_rel_t,1)./C.c);
temp=cross(n-b,b_dot,1);
func_int=cross(n,temp,1)./K.^2;
% 
% %slice f to N=400 small sections

f_sec=400;
Nf=fix(length(f_range)/f_sec);
f_sec_iter=1;

for f_iter=1:Nf
exp_wt=exp((2*pi*f_range(f_sec_iter:(f_sec*f_iter))')*phase_t);
P_t(:,f_sec_iter:(f_sec*f_iter))=transpose(exp_wt*transpose(func_int)).*dt;
f_sec_iter=f_sec*f_iter+1;
end

%get the result of f_sec down
if f_sec_iter<length(f_range)
exp_wt=exp((2*pi*f_range(f_sec_iter:end)')*phase_t);
P_t(:,f_sec_iter:end)=transpose(exp_wt*transpose(func_int)).*dt;
end
P_f=coe_c*sum(abs(P_t).^2,1);



end