function [r,r_rel,v,u_rel]=initial_condition(sigma_x,N,EM,C,E_type,save_str)
r={0,0,0};
v={0,0,0};
r_rel={0,0,0};
u_rel={0,0,0};

%----------------------------
%initial condition set all to zero
%----------------------------
for d_iter=1:3
% for x, y, z dimensions

r{d_iter}=zeros(N,EM.Nt);
v{d_iter}=zeros(N,EM.Nt);
r_rel{d_iter}=zeros(N,EM.Nt);
%u=gamma*v
u_rel{d_iter}=zeros(N,EM.Nt);
end

%--------------------------------
%single particle
%--------------------------------
if(N==1)
switch E_type

    case 'Radial'
        %cos 
        %r_rel{1}(1)=-5e-6;
        %sin
        r_rel{1}(1)=6.3e-6;
    case 'Toroidal_Ez'
        r_rel{1}(1)=5.17e-6;%sqrt(EM.q1*EM.q2/5);
    case 'TPF'
        r_rel{1}(1)= 0*2e-6;
    otherwise 
        r_rel{1}(1)=0;
end

else
%--------------------------------
%along x linear  
%--------------------------------
 % r{1}(:,1)=linspace(-sigma_x/2,sigma_x/2,N);
 %r_rel{1}(:,1)=linspace(0,5e-6,N);
 r_rel{1}(:,1)=linspace(0,sigma_x,N);

 %z dimension pass through the focus via propagation
 %t=0 always is at th focus of z=0. Make sure that at t=0 the electron move
 %right at z=0
 % vz=0.99*C.c;%0.99
 % r_rel{3}(:,1)=EM.t_arr(1)*vz;


%--------------------------------
% init square in x-y
%--------------------------------
% n_loop=fix(sqrt(N));
% x_arr=linspace(-sigma_x/sqrt(2),sigma_x/sqrt(2),n_loop);
% y_arr=linspace(-sigma_x/sqrt(2),sigma_x/sqrt(2),n_loop);
% n_count=1;
% for x_iter=1:n_loop
%     for y_iter=1:n_loop
%         %x
%         r{1}(n_count,1)=x_arr(x_iter);
%         r_rel{1}(n_count,1)=x_arr(x_iter);
%         %y
%         r{2}(n_count,1)=y_arr(y_iter);
%         r_rel{2}(n_count,1)=y_arr(y_iter);
%         n_count=n_count+1;
%     end
% end

%--------------------------------
% random initial position xy
%--------------------------------
%random nubmer is [0,1]
% R=sigma_x.*sqrt(rand(1,N));
% Theta=2.*rand(1,N).*pi;
% r_rel{1}(:,1)=R.*cos(Theta);
% r_rel{2}(:,1)=R.*sin(Theta);

%normal distribution very dense in center
% r_rel{1}(:,1)=0.5*sigma_x.*randn(1,N);
% r_rel{2}(:,1)=0.5*sigma_x.*randn(1,N);
% r_rel{3}(:,1)=EM.tau*C.c.*randn(1,N);

%evenly distributed
% r_rel{1}(:,1)=sigma_x.*rand(1,N);
% r_rel{2}(:,1)=sigma_x.*rand(1,N);
% r_rel{3}(:,1)=2*EM.tau*C.c.*rand(1,N);
% scatter3(r_rel{1}(:,1).*1e6,r_rel{2}(:,1).*1e6,r_rel{3}(:,1).*1e6)
% xlabel('x (um)')
% ylabel('y (um)')
% zlabel('z (um)')
% savefig(gcf,[save_str  'particle' num2str(N) '_initial_positions.fig'])
%--------------------------------
% initial v
%--------------------------------

% gamma=1/sqrt(1-sum(vz.^2./C.c^2));
% u_rel{3}(:,1)=gamma.*vz;

end



              
end