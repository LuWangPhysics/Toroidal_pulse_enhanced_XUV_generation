function [theta_f_max]=get_U_dOmega_dw(EM,C,r_rel_all,v_rel_all,save_str,draw_s,ID_max,theta_max)
%obtain number of particles
[N,~]=size(r_rel_all{1});
r_rel={0,0,0};
v_rel={0,0,0};



theta_arr=theta_max+linspace(-50*pi/180,50*pi/180,100);
theta_xyz=0;
switch draw_s
    case 'xz'
        %x-z plane
    r_obs=@(phi_obs) 10*[sin(phi_obs)*cos(theta_xyz),sin(phi_obs)*sin(theta_xyz),cos(phi_obs)];

    case 'xy'
        %x-y plane
    r_obs=@(phi_obs) 10*[cos(phi_obs),sin(phi_obs),0];
end


for n_ID=[ID_max]%1:N
   if N~=1
    for d_dim=1:3
        r_rel{d_dim}=r_rel_all{d_dim}(n_ID,:);
        v_rel{d_dim}=v_rel_all{d_dim}(n_ID,:);
    end
   else
        for d_dim=1:3
        r_rel{d_dim}=transpose(r_rel_all{d_dim}(:));
        v_rel{d_dim}=transpose(v_rel_all{d_dim}(:));
        end
   end


store_Power=zeros(fix(EM.Nt/2+1),length(theta_arr));
for i_theta=1:length(theta_arr) 
phi_obs=theta_arr(i_theta);
r_obs_detec=r_obs(phi_obs);


%--------------------
%calculate radiation power
%--------------------
[f_range,P_f]=get_power_spec_full(C,EM,r_rel,v_rel,r_obs_detec);
store_Power(1:length(P_f),i_theta)=P_f;

end

h=figure
imagesc(theta_arr.*180./pi,f_range./(EM.OM_eff/(2*pi)),store_Power(1:length(P_f),:))
xlabel('angle'); 
ylabel('harmonics')
title(['ID' num2str(n_ID)])
set(gca,'YDir','normal')
ylim([0,40])
savefig(h,[save_str  'P_angle_w' draw_s num2str(n_ID) '.fig']);


    
    
%calculate angle with maxium spectral frequency extend
f_weight=sum(store_Power(1:length(P_f),:).*f_range',1)./sum(store_Power(1:length(P_f),:),1);

h=figure
plot(theta_arr.*180./pi,f_weight);
xlabel('theta')
ylabel('eff frequency')
savefig(h,[save_str  'P_angle_f_effect_average.fig']);

temp=theta_arr(f_weight==max(f_weight));
theta_f_max=temp(1);
end
end