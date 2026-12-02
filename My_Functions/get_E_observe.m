function [t_obs,E_near,E_far]=get_E_observe(C,EM,r_rel,v_rel_t,r_obs,I0,om0)
t_obs=zeros(1,EM.Nt-2);
E_near=zeros(3,EM.Nt-2);
E_far=zeros(3,EM.Nt-2);

coe_c=C.e/(4*pi*C.eps0);
for i_iter=1:(EM.Nt-2)
r_rel_t=[r_rel{1}(i_iter),r_rel{2}(i_iter),r_rel{3}(i_iter)];
R=sqrt(sum((r_obs-r_rel_t).^2));
b=[v_rel_t{1}(i_iter),v_rel_t{2}(i_iter),v_rel_t{3}(i_iter)]./C.c;
n=(r_obs-r_rel_t)./R;
K=1-dot(n,b);
t_obs(i_iter)=EM.t_arr(i_iter)+R/C.c;

E_near(:,i_iter)=coe_c.*(n-b).*(1-sum(b.^2))./(K^3*R^2);

beta_dot=([v_rel_t{1}(i_iter+1),v_rel_t{2}(i_iter+1),v_rel_t{3}(i_iter+1)]-[v_rel_t{1}(i_iter),v_rel_t{2}(i_iter),v_rel_t{3}(i_iter)])./(C.c*EM.dt);
f_temp=cross((n-b),beta_dot);
f_vec=cross(n,f_temp);
E_far(:,i_iter)=coe_c.*f_vec./(C.c*K^3*R);
end
t_obs=t_obs-t_obs(1);


figure(Name=['I0=' num2str(I0,2) 'W/m^2'])
subplot(2,2,1)
plot(t_obs,E_near-E_near(:,1))
ylabel('E(t)')
xlabel('time')
title('near field')
legend('x','y','z')
subplot(2,2,2)
plot(t_obs,E_far-E_far(:,1))
title('far field')

dt_min=min(diff(t_obs))/2;
t_obs_interp=t_obs(1):dt_min:t_obs(end);
f=linspace(-1/(2*dt_min),1/(2*dt_min),length(t_obs_interp));
df=1/dt_min/length(t_obs_interp);
E_near_even=zeros(3,length(t_obs_interp));
E_far_even=zeros(3,length(t_obs_interp));
E_near_f=zeros(3,length(t_obs_interp));
E_far_f=zeros(3,length(t_obs_interp));
for d_iter=1:3
E_near_even(d_iter,:)=interp1(t_obs,E_near(d_iter,:),t_obs_interp);
E_far_even(d_iter,:)=interp1(t_obs,E_far(d_iter,:),t_obs_interp);
E_near_f(d_iter,:)=fftshift(fft(ifftshift(E_near_even(d_iter,:))))./(length(t_obs_interp)*df);
E_far_f(d_iter,:)=fftshift(fft(ifftshift(E_far_even(d_iter,:))))./(length(t_obs_interp)*df);
end


subplot(2,2,3)
plot((f)/(om0/2/pi),abs(E_near_f))
ylabel('|E(f)|')
yscale('log')
title('near field')
xlim([0,80])
subplot(2,2,4)
plot((f)/(om0/2/pi),abs(E_far_f))
title('far field')
yscale('log')
xlim([0,80])



end