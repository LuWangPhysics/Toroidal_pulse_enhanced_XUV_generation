clear all
clear classes 
addpath('My_Functions/')
addpath('My_Structures/')
addpath('/Users/luwang1/Documents/uottawa/codes/my_plot_scheme/')
addpath('/Users/luwang1/Documents/uottawa/codes/my_plot_scheme/print_file')
C=Const;

sigma_x=15e-6;
tau=4.12e-15;


%-------------------------------------
%select type of input field 
%-------------------------------------
% Gaussian, Vortex, Radial, Toroidal_Ez, Toroidal_Bz
% Name_type={'Gaussian', 'Vortex', 'Radial', 'Toroidal_Ez'};
% E_type='Toroidal_Ez';
% lambda0=0.8e-6;
%---------------------------
%E_type='Radial'; %'TPF' 'Gaussian'
E_type='Gaussian';
lambda0=0.8e-6/0.31;


E0=2e12;%*0.977;
CEP=pi/2;
N=1;

C=C.init(lambda0);
EM=Field_input;
EM=EM.init(tau,E0,C,sigma_x,E_type,CEP);


%-------------------------------------
%derived pulse propertie 
%-------------------------------------
Energy_total=energy_field(C,EM);

P=My_plot;
save_str=[E_type '_CEP' num2str(CEP) '_energyJ' num2str(Energy_total,3)  '_N' num2str(N)];
P=P.save(save_str);
P.P_field(EM,E_type,sigma_x);


[r,r_rel,v,u_rel]=initial_condition(sigma_x,N,EM,C,E_type,save_str);

%NUM=RK4;
NUM=Boris;
NUM=NUM.init(EM.dt,C);


for t_iter=1:EM.Nt-1

    for n_iter=1:N
        %assume homogeneous EM field 
        [v,u_rel,r,r_rel]=NUM.update(EM,v,u_rel,r,r_rel,n_iter,t_iter);
  
    end

end

%--------------------
%plot velocity and location
%--------------------
v_rel_t=get_v_rel(u_rel,EM,C);
%P.v_t(v_rel_t,v,EM,C);
P.r_t(v_rel_t,r_rel,r,EM,C);



%--------------------
%get emission for each particle
%data processcalculate radiation dU/dOmega
%--------------------
%choose xz or xy plane
draw_observe='xz';
[ID_peak,theta_max]=P_angle_dt(r_rel,v_rel_t,EM,C,save_str,draw_observe);
%--------------------
%get emission for the single particle with maximum power
%dU/dOmega/dw
%--------------------
theta_f_max=get_U_dOmega_dw(EM,C,r_rel,v_rel_t,save_str,draw_observe,ID_peak,theta_max);
%--------------------
%get E at given angle as a function of t not t_retard
%--------------------
[f_peak,t_interp,Et_interp,r_interp,f_norm,Ef]=get_E_rad(C,EM,r_rel,v_rel_t,theta_f_max,ID_peak,save_str);

%--------------------
%get averaged emission for all particles
%dU/dOmega/dw averaged
%--------------------
% theta_max_ave=get_U_dOmega_dw_average(EM,C,r_rel,v_rel_t,save_str,draw_observe);
% [f_peak,t_interp,Et_interp,f_norm,Ef]=get_E_rad_average(C,EM,r_rel,v_rel_t,theta_max_ave,save_str);
% t_windown_Fourier(C,EM,t_interp,Et_interp,0,f_peak,save_str)


