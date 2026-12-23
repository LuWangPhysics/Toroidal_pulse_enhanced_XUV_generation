function [t_obs,E_near,E_far]=get_E_observe_non_rel(C,EM,r_rel,v_rel_t,r_obs)
t_obs=zeros(1,EM.Nt-2);
E_near=zeros(3,EM.Nt-2);
E_far=zeros(3,EM.Nt-2);

coe_c=C.e/(4*pi*C.eps0);
for i_iter=1:(EM.Nt-2)
r_rel_t=[r_rel{1}(i_iter),r_rel{2}(i_iter),r_rel{3}(i_iter)];
R=sqrt(sum((r_obs-r_rel_t).^2));
b=0.*[v_rel_t{1}(i_iter),v_rel_t{2}(i_iter),v_rel_t{3}(i_iter)]./C.c;
n=(r_obs-r_rel_t)./R;
K=1;
t_obs(i_iter)=EM.t_arr(i_iter)+R/C.c;

E_near(:,i_iter)=coe_c.*(n-b).*(1-sum(b.^2))./(K^3*R^2);

beta_dot=([v_rel_t{1}(i_iter+1),v_rel_t{2}(i_iter+1),v_rel_t{3}(i_iter+1)]-[v_rel_t{1}(i_iter),v_rel_t{2}(i_iter),v_rel_t{3}(i_iter)])./(C.c*EM.dt);
f_temp=cross((n-b),beta_dot);
f_vec=cross(n,f_temp);
E_far(:,i_iter)=coe_c.*f_vec./(C.c*K^3*R);
end
t_obs=t_obs-t_obs(1);
end