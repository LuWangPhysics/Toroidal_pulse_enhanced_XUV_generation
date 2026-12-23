function [ID_max,theta_max]=P_angle_dt(r_rel,v_t_all,EM,C,save_str,draw_s)


theta_arr=linspace(0,2*pi,360);

dt=EM.t_arr(2)-EM.t_arr(1);
[N,~]=size(v_t_all{1});
P_max=zeros(1,N);
Plot_x=zeros(1,N);
theta_max_arr=zeros(1,N);

for N_iter=1:N
    P_theta=zeros(1,length(theta_arr));
    if N==1
        v_t=v_t_all;
    else
        for d_iter=1:3
        v_t{d_iter}=v_t_all{d_iter}(N_iter,:);
        end
    end
    for i_theta=1:length(P_theta) 
    phi_obs=theta_arr(i_theta);
    theta_xyz=0;
    switch draw_s
        case 'xz'
          %x-z plane
            n_observe=[sin(phi_obs)*cos(theta_xyz),sin(phi_obs)*sin(theta_xyz),cos(phi_obs)];
   
        case 'xy'
             %x-y plane
           n_observe=[cos(phi_obs),sin(phi_obs),0];
    end
    for i_iter=1:EM.Nt-2      
    
    beta_dot=([v_t{1}(i_iter+1),v_t{2}(i_iter+1),v_t{3}(i_iter+1)]-[v_t{1}(i_iter),v_t{2}(i_iter),v_t{3}(i_iter)])./(C.c*EM.dt);
    b=[v_t{1}(i_iter),v_t{2}(i_iter),v_t{3}(i_iter)]./C.c;
    K=1-sum(b.*n_observe);
    %should be K^6 but dt=dt_r dt/dt_r gives one K
    Coe=dt*C.e^2*C.c*C.mu0/((4*pi)^2*K^5);
    f_temp=cross((n_observe-b),beta_dot);
    f_vec=cross(n_observe,f_temp);
    P_theta(i_theta)=P_theta(i_theta)+Coe.*sum(abs(f_vec).^2);
    end
    
    end
    %store the x initial position
    Plot_x(N_iter)=r_rel{1}(N_iter,1);
    P_max(N_iter)=max(P_theta); 
    temp=theta_arr(P_theta==max(P_theta));
    theta_max_arr(N_iter)=temp(1);


    %plot the anglular dependence of each particle
    % figure
    % polarplot(theta_arr,P_theta);
    % savefig(h,[save_str  'P_angle_average_pol' num2str(N_iter) '.fig']);
    % 

 
end

if(N~=1)
h1=figure
plot(Plot_x,P_max)
%plot(1:N,P_max)
ylabel('peak power')
savefig(h1,[save_str  draw_s 'P_peak.fig']);
end
ID_max=find(P_max==max(P_max));
theta_max=theta_max_arr(ID_max);

%--------------------
%plot the peak power
%--------------------
    N_iter=ID_max;
    P_theta=zeros(1,length(theta_arr));
    if N==1
        v_t=v_t_all;
    else
        for d_iter=1:3
        v_t{d_iter}=v_t_all{d_iter}(N_iter,:);
        end
    end
    for i_theta=1:length(P_theta) 
    phi_obs=theta_arr(i_theta);
    theta_xyz=0;
    switch draw_s
        case 'xz'
          %x-z plane
            n_observe=[sin(phi_obs)*cos(theta_xyz),sin(phi_obs)*sin(theta_xyz),cos(phi_obs)];
   
        case 'xy'
             %x-y plane
           n_observe=[cos(phi_obs),sin(phi_obs),0];
    end
    for i_iter=1:EM.Nt-2      
    
    beta_dot=([v_t{1}(i_iter+1),v_t{2}(i_iter+1),v_t{3}(i_iter+1)]-[v_t{1}(i_iter),v_t{2}(i_iter),v_t{3}(i_iter)])./(C.c*EM.dt);
    b=[v_t{1}(i_iter),v_t{2}(i_iter),v_t{3}(i_iter)]./C.c;
    K=1-sum(b.*n_observe);
    %should be K^6 but dt=dt_r dt/dt_r gives one K
    Coe=dt*C.e^2*C.c*C.mu0/((4*pi)^2*K^5);
    f_temp=cross((n_observe-b),beta_dot);
    f_vec=cross(n_observe,f_temp);
    P_theta(i_theta)=P_theta(i_theta)+Coe.*sum(abs(f_vec).^2);
    end
    
    end

    h=figure
    polarplot(theta_arr,P_theta./max(P_theta));
    savefig(h,[save_str  'P_angle' draw_s num2str(N_iter) '.fig']);







end