classdef Boris
properties

    dt;
    m;
    c;
    q;

end

methods
    function obj=init(obj,dt,C)
        obj.dt=dt;
        obj.q=-C.e;
        obj.m=C.m;
        obj.c=C.c;

    end

    function [v,u_rel,r,r_rel]=update(obj,EM,v,u_rel,r,r_rel,N_p,t_iter)

        v_old=[v{1}(N_p,t_iter),v{2}(N_p,t_iter),v{3}(N_p,t_iter)];
        u_old=[u_rel{1}(N_p,t_iter),u_rel{2}(N_p,t_iter),u_rel{3}(N_p,t_iter)];


        v_m=[0,0,0];
        u_m=[0,0,0];
        t_loop=EM.t_arr(t_iter);
        % FE=(obj.q./obj.m)*[EM.Ex(t_loop,0,0,0),0,0];
        %B_coe=(obj.q./obj.m)*[0,EM.By(t_loop,0,0,0),0];
        % FE_r=(obj.q./obj.m)*[EM.Ex(t_loop,0,0,0),0,0];
        % B_coe_r=(obj.q./obj.m)*[0,EM.By(t_loop,0,0,0),0];
        % FE=(obj.q./obj.m)*[EM.Ex(t_loop,r{1}(N_p,t_iter),r{2}(N_p,t_iter),r{3}(N_p,t_iter)),0,0];
        % B_coe=(obj.q./obj.m)*[0,EM.By(t_loop,r{1}(N_p,t_iter),r{2}(N_p,t_iter),r{3}(N_p,t_iter)),0];

        FE_r=(obj.q./obj.m)*[EM.Ex(t_loop,r_rel{1}(N_p,t_iter),r_rel{2}(N_p,t_iter),r_rel{3}(N_p,t_iter)),...
            EM.Ey(t_loop,r_rel{1}(N_p,t_iter),r_rel{2}(N_p,t_iter),r_rel{3}(N_p,t_iter)),...
            EM.Ez(t_loop,r_rel{1}(N_p,t_iter),r_rel{2}(N_p,t_iter),r_rel{3}(N_p,t_iter))];
        B_coe_r=(obj.q./obj.m)*[EM.Bx(t_loop,r_rel{1}(N_p,t_iter),r_rel{2}(N_p,t_iter),r_rel{3}(N_p,t_iter)),...
            EM.By(t_loop,r_rel{1}(N_p,t_iter),r_rel{2}(N_p,t_iter),r_rel{3}(N_p,t_iter)),...
            EM.Bz(t_loop,r_rel{1}(N_p,t_iter),r_rel{2}(N_p,t_iter),r_rel{3}(N_p,t_iter))];

        %nothing is happening in y dimension (B dimension!)
       for n_dim=1:3
          % v_m(n_dim)=v_old(n_dim)+FE(n_dim)*(obj.dt/2); 
           u_m(n_dim)=u_old(n_dim)+FE_r(n_dim)*(obj.dt/2); 
       end
       %this is the velocity verticla to both B and v_new-v_old
       %---------------------
       %for non_relativistic
       %---------------------
        % v_prime=v_m+cross(v_m,B_coe).*(obj.dt/2);
        % v_p=v_m+cross(v_prime,B_coe).*obj.dt./(1+sum((B_coe.*obj.dt./2).^2));
       %---------------------
       %for relativistic
       %---------------------
        gamma_reverse=1./sqrt(1+sum(u_m.^2)/obj.c^2); 
        v_m_rel=u_m.*gamma_reverse;
        u_prime=u_m+cross(v_m_rel,B_coe_r).*(obj.dt/2);
        v_prime=u_prime./sqrt(1+sum(u_prime.^2)/obj.c^2); 
        u_p=u_m+cross(v_prime,B_coe_r).*obj.dt./(1+sum((B_coe_r.*obj.dt./2).^2));
       % 
       for n_dim=1:3
        %v{n_dim}(N_p,t_iter+1)= v_p(n_dim)+FE(n_dim)*(obj.dt/2);
        u_rel{n_dim}(N_p,t_iter+1)= u_p(n_dim)+FE_r(n_dim)*(obj.dt/2);
        r{n_dim}(N_p,t_iter+1)=r{n_dim}(N_p,t_iter)+obj.dt.*v{n_dim}(N_p,t_iter+1);
       end
    
       gamma_reverse=1./sqrt(1+(u_rel{1}(N_p,t_iter+1).^2+u_rel{2}(N_p,t_iter+1).^2+u_rel{3}(N_p,t_iter+1).^2)/obj.c^2); 
        
       for n_dim=1:3
            r_rel{n_dim}(N_p,t_iter+1)= r_rel{n_dim}(N_p,t_iter)+u_rel{n_dim}(N_p,t_iter+1).*gamma_reverse.*obj.dt;
       end
 
    end


end

end