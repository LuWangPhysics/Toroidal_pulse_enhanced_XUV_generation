function F_along_trajec(C,EM,r_rel,u_rel,N_ID,save_str)

dt=EM.t_arr(2)-EM.t_arr(1);
F_traj=zeros(3,length(EM.t_arr));
% F_E=zeros(3,length(EM.t_arr));
% F_B=zeros(3,length(EM.t_arr));
p_t=zeros(3,length(EM.t_arr));
for t_iter=1:(length(EM.t_arr))
r=[r_rel{1}(N_ID,t_iter),r_rel{2}(N_ID,t_iter),r_rel{3}(N_ID,t_iter)];
u=[u_rel{1}(N_ID,t_iter),u_rel{2}(N_ID,t_iter),u_rel{3}(N_ID,t_iter)];

gamma_reverse=1./sqrt(1+(u(1).^2+u(2).^2+u(3).^2)/C.c^2); 
        
v=u.*gamma_reverse;

gamma=1./sqrt(1-sum(v.^2)./C.c^2);

 % t0=EM.t_arr(t_iter);
 % FE_r=(C.q)*[EM.Ex(t0,r(1),r(2),r(3)),EM.Ey(t0,r(1),r(2),r(3)),EM.Ez(t0,r(1),r(2),r(3))];
 % B_coe_r=(C.q)*[EM.Bx(t0,r(1),r(2),r(3)),EM.By(t0,r(1),r(2),r(3)),EM.Bz(t0,r(1),r(2),r(3))];

% F_E(:,t_iter)=FE_r;
% F_B(:,t_iter)=cross(v,B_coe_r);
p_t(:,t_iter)=gamma.*v*C.m;
end
F_traj(:,1:end-1)=diff(p_t,[],2)./dt;
figure
subplot(1,2,1)
plot(EM.t_arr.*1e15,F_traj)
xlabel('time (fs)')
ylabel('force (kg m/s^2)')
legend('x','y','z')

Ef=zeros(size(F_traj));
for d_iter=1:3
[f,Ef(d_iter,:)]=FT_t_to_f(EM.t_arr,F_traj(d_iter,:));
end
subplot(1,2,2)
f0=EM.OM_eff/(2*pi);
plot(f./f0,abs(Ef))
xlim([0,8])
xlabel('$\omega/\omega_c$')
savefig(gcf,[save_str  'force_along_traj.fig'])
t=EM.t_arr(1:end-1);
om_c=EM.OM_eff;
save([save_str 'force.mat'], 't', 'F_traj','om_c');

figure
plot(EM.t_arr.*1e15,p_t)
xlabel('time (fs)')
ylabel('df force dt')
legend('x','y','z')
% figure
% plot(EM.t_arr.*1e15,F_traj_r)
% xlabel('time (fs)')
% ylabel('force (kg m/s^2)')
% legend('x','y','z')
end