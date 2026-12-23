function [f_peak,t_interp,Et_interp,f_norm,Ef]=get_E_rad_average(C,EM,r_rel,v_rel_t,phi_obs,save_str)

[N,~]=size(r_rel{1});
%a 10 meters away abservor in the x-z plane
theta_xyz=0;
R_distance=10;
r_obs=R_distance*[sin(phi_obs)*cos(theta_xyz),sin(phi_obs)*sin(theta_xyz),cos(phi_obs)];

dt_r=EM.t_arr(2)-EM.t_arr(1);
coe_c=C.e/(4*pi*C.eps0*C.c);

%define the single t in the observer frame for all E fields 
t=EM.t_arr+R_distance./C.c;
t_interp=linspace(t(1),t(end),length(t));
Et_interp=zeros(3,length(t));
Ef=zeros(3,length(t));
f_peak_arr=zeros(1,3);
for N_iter=1:N
        r_rel_t=[r_rel{1}(N_iter,:);r_rel{2}(N_iter,:);r_rel{3}(N_iter,:)];
        R=sqrt(sum((r_obs'-r_rel_t).^2,1));
        n=(r_obs'-r_rel_t)./R;
        
        b=[v_rel_t{1}(N_iter,:);v_rel_t{2}(N_iter,:);v_rel_t{3}(N_iter,:)]./C.c;
        b_dot=(b(:,2:end)-b(:,1:end-1))./dt_r;
        b_dot(1:3,length(b))=b_dot(:,length(b)-1);
        K=1-sum(n.*b,1);
        
        temp=cross(n-b,b_dot,1);
        temp2=cross(n,temp,1)./K.^3./R;
        E_rad=coe_c.*temp2;
     

        t=EM.t_arr+R./C.c; %not evenly distributed array


        for d_iter=1:3
         Et_interp(d_iter,:)= Et_interp(d_iter,:)+interp1(t,E_rad(d_iter,:),t_interp,'pchip',0);
        end


end

%Fourier transform to Frequency domain
for d_iter=1:3
[f,Ef(d_iter,:)]=FT_t_to_f(t_interp, Et_interp(d_iter,:));
%two maximum at possitive and negative frequecies. 
temp=f(abs(Ef(d_iter,:))==max(abs(Ef(d_iter,:))));
f_peak_arr(d_iter)=temp(2);
end
t_interp=t_interp-t_interp(1);
f_peak=max(f_peak_arr);
figure;
subplot(1,2,1)
plot(t_interp.*1e15,[Et_interp(1,:);Et_interp(2,:);Et_interp(3,:)]);
legend('Ex','Ey','Ez')

subplot(1,2,2)
f0=EM.OM_eff/(2*pi);
%f_norm=f./f0;
energy_plot=f*2.*pi.*C.hbar/C.e;
plot(energy_plot,[abs(Ef(1,:));abs(Ef(2,:));abs(Ef(3,:))])
xlim([0,90])
legend('Ex','Ey','Ez')
xlabel('eV')
savefig(gcf,[save_str   '_Etf_peak_observer.fig'])


end