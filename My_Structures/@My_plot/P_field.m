function P_field(obj,EM, E_type,sigma_x)


            % ---------------------------------------------
             %for TM toriodal pulse
              % ---------------------------------------------
              z0=0e-6;
             figure
             switch E_type
                 case  'Gaussian'
                 subplot(1,2,1)
                 plot(EM.t_arr./1e-15,[EM.Ex(EM.t_arr,0,0,z0);EM.Ey(EM.t_arr,0,0,z0);EM.Ez(EM.t_arr,0,0,z0)])
                 legend('Ex','Ey','Ez')
                 ylabel('E(t) [V/m]')
                 subplot(1,2,2)
                 plot(EM.t_arr./1e-15,[EM.Bx(EM.t_arr,0,0,z0);EM.By(EM.t_arr,0,0,z0);EM.Bz(EM.t_arr,0,0,z0)])
                 legend('Bx','By','Bz')
                 ylabel('B(t) [T]')

                  [f,Ef]=FT_t_to_f(EM.t_arr,real(EM.Ex(EM.t_arr,0,0,z0)));
                  case 'Radial'

                 subplot(1,2,1)
                 plot(EM.t_arr./1e-15,[real(EM.Er(EM.t_arr,EM.sigma_x/sqrt(2),0,z0));real(EM.Ez(EM.t_arr,0,0,z0))])
                 legend('Er','Ez')
                 ylabel('E(t) [V/m]')
                 subplot(1,2,2)
                 plot(EM.t_arr./1e-15,[real(EM.B_theta(EM.t_arr,EM.sigma_x/sqrt(2),0,z0))])
                 legend('Btheta')
                   ylabel('B(t) [T]')
                  [f,Ef]=FT_t_to_f(EM.t_arr,real(EM.Er(EM.t_arr,EM.sigma_x/sqrt(2),0,z0)));
                 case 'Toroidal_Ez'
                 x_peak=sqrt(EM.q1*EM.q2/5);

                 subplot(1,2,1)
                 plot(EM.t_arr./1e-15,[real(EM.Er(EM.t_arr,x_peak,0,z0));real(EM.Ez(EM.t_arr,0,0,z0))])
                 legend('Er','Ez')
                 xlabel('time (fs)')
                 ylabel('E(t) [V/m]')
                 subplot(1,2,2)
                 plot(EM.t_arr./1e-15,[real(EM.B_theta(EM.t_arr,x_peak,0,z0))])
                 xlabel('time (fs)')
                 legend('Btheta')
                       ylabel('B(t) [T]')
                  [f,Ef]=FT_t_to_f(EM.t_arr,real(EM.Er(EM.t_arr,x_peak,0,z0)));
                 case 'Toroidal_Bz'
                  x_peak=sqrt(EM.q1*EM.q2/5);
                 subplot(1,2,1)
                 plot(EM.t_arr./1e-15,[real(EM.Br(EM.t_arr,x_peak,0,z0));real(EM.Bz(EM.t_arr,0,0,z0))])
                 legend('Br','Bz')

                 xlabel('time (fs)')
                 subplot(1,2,2)
                 plot(EM.t_arr./1e-15,[real(EM.E_theta(EM.t_arr, x_peak,0,z0))])
                 legend('Etheta')
                 xlabel('time (fs)')
                 ylabel('B(t) [T]')
                 [f,Ef]=FT_t_to_f(EM.t_arr,real(EM.E_theta(EM.t_arr,x_peak,0,z0)));
                 otherwise
                  subplot(1,2,1)
                 plot(EM.t_arr./1e-15,[EM.Ex(EM.t_arr,0,0,z0);EM.Ey(EM.t_arr,0,0,z0);EM.Ez(EM.t_arr,0,0,z0)])
                 legend('Ex','Ey','Ez')
                   ylabel('E(t) [V/m]')
                 subplot(1,2,2)
                 plot(EM.t_arr./1e-15,[EM.Bx(EM.t_arr,0,0,z0);EM.By(EM.t_arr,0,0,z0);EM.Bz(EM.t_arr,0,0,z0)])
                 legend('Bx','By','Bz')
                       ylabel('B(t) [T]')

                  [f,Ef]=FT_t_to_f(EM.t_arr,real(EM.Ex(EM.t_arr,0,0,z0)));
             end
            
             savefig(gcf,[obj.save_str 'Et_peak.fig'])


           %   figure
           %   plot(f./(EM.OM_eff/(2*pi)),abs(Ef)./max(abs(Ef)))
           % % set(gca,'YScale','Log')
           %   xlim([0,6])


end


       