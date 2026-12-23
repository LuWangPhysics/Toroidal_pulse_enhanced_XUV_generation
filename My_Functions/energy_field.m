function U=energy_field(C,EM)
              x=linspace(-4*EM.sigma_x,4*EM.sigma_x,1001);
              y=linspace(-4*EM.sigma_x,4*EM.sigma_x,1002)';

             z=linspace(-9*C.c*EM.tau,9*C.c*EM.tau,1801)';
             %t=linspace(-30*EM.tau,30*EM.tau,9001)';
             t=linspace(-8*EM.tau,8*EM.tau,2001)';
             U=0;
             U_r=0;
             U_z=0;
             dx=x(2)-x(1);
             dy=y(2)-y(1);
             dz=z(2)-z(1);
             Uz_slice=zeros(size(z));
             profile_x=0;
             profile_y=0;


             for z_iter=1:length(z)
             %for t_iter=1:length(t)
                 t0=0;%t(t_iter);
                 z0=z(z_iter);
                 Ex=EM.Ex(t0,x,y,z0);
                 Ey=EM.Ey(t0,x,y,z0);
                 Ez=EM.Ez(t0,x,y,z0);
                 Bx=EM.Bx(t0,x,y,z0);
                 By=EM.By(t0,x,y,z0);
                 Bz=EM.Bz(t0,x,y,z0);

                temp=real(Ex).^2+real(Ey).^2+real(Ez).^2+C.c^2.*(real(Bx).^2+real(By).^2+real(Bz).^2);
                %temp_r=real(Ex).^2+real(Ey).^2;
                Uz_slice(z_iter)=C.eps0.*sum(sum(temp))*dx*dy*dz;
                U_r=U_r+sum(sum(real(Ex).^2+real(Ey).^2)).*dx.*dy.*dz;
                U_z=U_z+sum(sum((real(Ez).^2))).*dx.*dy.*dz;
                U=U+C.eps0.*sum(sum(temp)).*dx.*dy.*dz;
                %integrated over y
                profile_y=profile_y+C.eps0.*temp(:,fix(length(x)/2))*dz;  
                %choose a slice at y=0, Energy density J/m^2
                profile_x=profile_x+C.eps0.*temp(fix(length(y)/2),:)*dz; 


             end
% figure
% plot(z./C.lambda0,C.eps0.*Uz_slice)
% xlabel('z/\lambda_0')
% ylabel('energy (J)')
%E_few_cycle_Gaussain=2*C.c*C.eps0*EM.E0^2*(pi*EM.sigma_x^2/2).*(1/(EM.tau*C.omega0^2)+EM.tau-exp(-C.omega0^2*EM.tau^2/2)/EM.tau/C.omega0^2)*(sqrt(pi/2)/2);
end