function [theta_max_ave]=get_U_dOmega_dw_average(EM,C,r_rel_all,v_rel_all,save_str,draw_s)
%obtain number of particles
[N,~]=size(r_rel_all{1});

theta_arr=linspace(0,2*pi,180);
theta_xyz=0;
switch draw_s
    case 'xz'
        %x-z plane
    r_obs=@(phi_obs) 10*[sin(phi_obs)*cos(theta_xyz),sin(phi_obs)*sin(theta_xyz),cos(phi_obs)];

    case 'xy'
        %x-y plane
    r_obs=@(phi_obs) 10*[cos(phi_obs),sin(phi_obs),0];
end

dt=EM.t_arr(3)-EM.t_arr(2);
f=linspace(-1/(2*dt),1/(2*dt),length(EM.t_arr));
f_half=f(fix(length(f)/2):end);
N_end=sum(f_half<(70*EM.OM_eff/2/pi));
f_range=f_half(1:N_end);
df=f(2)-f(1);
coe_c=C.e^2/(16*pi^2*C.eps0*C.c);


store_Power=zeros(length(f_range),length(theta_arr));
phase_t={};
func_int={};

for i_theta=1:length(theta_arr) 
phi_obs=theta_arr(i_theta);
r_obs_detec=r_obs(phi_obs);



%--------------------
%emission from each particle
%--------------------
for N_iter=1:N
    r_rel_t=[r_rel_all{1}(N_iter,:);r_rel_all{2}(N_iter,:);r_rel_all{3}(N_iter,:)];
    R=sqrt(sum((r_obs_detec'-r_rel_t).^2,1));
    n=(r_obs_detec'-r_rel_t)./R;
    b=[v_rel_all{1}(N_iter,:);v_rel_all{2}(N_iter,:);v_rel_all{3}(N_iter,:)]./C.c;
    b_dot=(b(:,2:end)-b(:,1:end-1))./dt;
    b_dot(1:3,length(b))=b_dot(:,length(b)-1);
    K=1-sum(n.*b,1);
    phase_t{N_iter}=1i*(EM.t_arr-sum(n.*r_rel_t,1)./C.c);
    temp=cross(n-b,b_dot,1);
    func_int{N_iter}=cross(n,temp,1)./K.^2;

end

f_sec=400;
Nf=fix(length(f_range)/f_sec);
P_t=zeros(3,length(f_range));
%--------------------
%sum contribution from all particles
%--------------------
for N_iter=1:N

    f_sec_iter=1;
    for f_iter=1:Nf
    exp_wt=exp((2*pi*f_range(f_sec_iter:(f_sec*f_iter))')*phase_t{N_iter});
    P_t(:,f_sec_iter:(f_sec*f_iter))=P_t(:,f_sec_iter:(f_sec*f_iter))+transpose(exp_wt*transpose(func_int{N_iter})).*dt;
    f_sec_iter=f_sec*f_iter+1;
    end    

    if f_sec_iter<length(f_range)
    exp_wt=exp((2*pi*f_range(f_sec_iter:end)')*phase_t{N_iter});
    P_t(:,f_sec_iter:end)=P_t(:,f_sec_iter:end)+transpose(exp_wt*transpose(func_int{N_iter})).*dt;
    end
end


store_Power(:,i_theta)=coe_c*sum(abs(P_t).^2,1);



end


h=figure
imagesc(theta_arr.*180./pi,f_range./(EM.OM_eff/(2*pi)),store_Power)
xlabel('angle'); 
ylabel('harmonics')
title('average')
set(gca,'YDir','normal')
ylim([0,40])

savefig(h,[save_str  'P_angle_w_average.fig']);

%calculate emission at all angles
P_theta=sum(store_Power,1)*df;

h=figure
polarplot(theta_arr,P_theta);
savefig(h,[save_str  'P_angle_average_pol.fig']);



%calculate angle with maxium spectral frequency extend
f_weight=sum(store_Power.*f_range',1)./sum(store_Power,1);

h=figure
plot(theta_arr,f_weight);
xlabel('theta')
ylabel('eff frequency')
savefig(h,[save_str  'P_angle_f_effect_average.fig']);

temp=theta_arr(f_weight==max(f_weight));
theta_max_ave=temp(1);

P_given_angle=store_Power(:,f_weight==max(f_weight));

% h=figure
% plot(f_range.*(2*pi*C.hbar)/C.e,P_given_angle);
% xlabel('energy (eV)')
% ylabel('dU/d\Omega/d\omega at given angle')
% savefig(h,[save_str  'P_f_effect_at_max_angle_average.fig']);

%---------------
%change from [J/r/Omega] to [N/sr/eV]
%---------------
%n_plot=P_given_angle./(C.hbar^2.*2*pi*f_range'./C.e); % [N/sr/eV]
n_plot=P_given_angle./(C.hbar./C.e); % [J/sr/eV]
h=figure
plot(C.hbar.*2*pi.*f_range./C.e,n_plot);
xlabel('energy (eV)')
ylabel('J/eV/sr')
set(gca,'Yscale','Log')
savefig(h,[save_str  'J_perSolidAngle_per_eV.fig']);

% df=f(2)-f(1);
% N_group=fix((EM.OM_eff/(2*pi))/df);
% N_rep=floor(length(f_range)/N_group);
% bar_plot=zeros(1,N_rep);
% for i_iter=1:N_rep
%     n_range=(i_iter-1)*N_group+(1:N_group);
%     bar_plot(i_iter)=sum(n_plot(n_range))*(df*2*pi*C.hbar);
% end
% 
% %the first index is to shift the x axis to center of the sumed array
% xAxis_energy=C.hbar.*2*pi.*(df*N_group/2)./C.e+C.hbar.*2*pi.*f_range(1:N_group:(N_group*N_rep))./C.e;
% yyaxis right
% hold on
% bar(xAxis_energy,bar_plot);
% ylabel('photon number n')
% savefig(h,[save_str  'PhtonNumber_perSolidAngle_perEnergy_bar.fig']);
% xlabel('energy (eV)')
% set(gca,'Yscale','Log')
end
