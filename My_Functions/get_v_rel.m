function v_t=get_v_rel(u_rel,EM,C)
for i_iter=1:3
v_t{i_iter}=u_rel{i_iter}.*0;
end
for t_iter=1:EM.Nt
gamma_reverse=1./sqrt(1+(u_rel{1}(:,t_iter).^2+u_rel{2}(:,t_iter).^2+u_rel{3}(:,t_iter).^2)/C.c^2); 
for d_iter=1:3
    v_t{d_iter}(:,t_iter)= u_rel{d_iter}(:,t_iter).*gamma_reverse;
end

end
end