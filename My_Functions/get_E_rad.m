function [f_peak,t_interp,Et_interp,r_interp,f_norm,Ef]=get_E_rad(C,EM,r_rel,v_rel_t,phi_obs,ID_max,save_str)



%a 10 meters away abservor in the x-z plane
theta_xyz=0;
r_obs=10*[sin(phi_obs)*cos(theta_xyz),sin(phi_obs)*sin(theta_xyz),cos(phi_obs)];

dt_r=EM.t_arr(2)-EM.t_arr(1);

coe_c=C.e/(4*pi*C.eps0*C.c);



r_rel_t=[r_rel{1}(ID_max,:);r_rel{2}(ID_max,:);r_rel{3}(ID_max,:)];
R=sqrt(sum((r_obs'-r_rel_t).^2,1));
n=(r_obs'-r_rel_t)./R;

b=[v_rel_t{1}(ID_max,:);v_rel_t{2}(ID_max,:);v_rel_t{3}(ID_max,:)]./C.c;
b_dot=(b(:,2:end)-b(:,1:end-1))./dt_r;
b_dot(1:3,length(b))=b_dot(:,length(b)-1);
K=1-sum(n.*b,1);

temp=cross(n-b,b_dot,1);
temp2=cross(n,temp,1)./K.^3./R;
E_rad=coe_c.*temp2;
% 
t_r=EM.t_arr;
t=t_r+R./C.c;
t=t-t(1);
t_interp=linspace(t(1),t(end),length(t_r));
Et_interp=zeros(size(E_rad));
r_interp=zeros(size(E_rad));
Ef=zeros(size(E_rad));
for d_iter=1:3
 Et_interp(d_iter,:)= interp1(t,E_rad(d_iter,:),t_interp);
 r_interp(d_iter,:)= interp1(t,r_rel_t(d_iter,:),t_interp);
 [f,Ef(d_iter,:)]=FT_t_to_f(t_interp, Et_interp(d_iter,:));
end
figure;
subplot(1,2,1)
plot(t_interp.*1e15,[Et_interp(1,:);Et_interp(2,:);Et_interp(3,:)]);
legend('Ex','Ey','Ez')
subplot(1,2,2)
f0=EM.OM_eff/(2*pi);
f_norm=f./f0;
energy_plot=f*2.*pi.*C.hbar/C.e;
plot(energy_plot,[abs(Ef(1,:));abs(Ef(2,:));abs(Ef(3,:))])
f_peak=f(abs(Ef(3,:))==max(abs(Ef(3,:))));
f_peak=f_peak(2);
xlim([0,90])
legend('Ex','Ey','Ez')
xlabel('eV')
savefig(gcf,[save_str   '_Etf_peak_observer.fig'])

figure;
plot(t_interp.*1e15,[r_interp(1,:);r_interp(2,:);r_interp(3,:)]);
legend('rx','ry','rz')
xlabel('time rest frame (fs)')
savefig(gcf,[save_str   '_r_peak_observer.fig'])
%yscale('log')
end