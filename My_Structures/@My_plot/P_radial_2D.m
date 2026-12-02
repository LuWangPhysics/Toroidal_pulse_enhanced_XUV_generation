 function P_radial_2D(obj,EM,C)
             x=linspace(-30*C.lambda0,30*C.lambda0,400);
             y=x';
             z=linspace(-25*C.lambda0,25*C.lambda0,2000)';
             t0=0*2*C.lambda0/C.c;%0*EM.t_arr(31000);
            
             %--------------------
             %Bz
             %--------------------
              % name_arr={'B_\rho','Bz','E_\theta'};
              % P_xy={EM.Br( t0,x,y,0),EM.Bz( t0,x,y,0),EM.E_theta( t0,x,y,0)};
              % P_xz={EM.Br( t0,x,0,z),EM.Bz( t0,x,0,z),EM.E_theta( t0,x,0,z)};
             %--------------------
             %Ez
             %--------------------
             name_arr={'E_\rho','Ez','B_\theta'};
             P_xy={EM.Er( t0,x,y,0),EM.Ez( t0,x,y,0),EM.B_theta( t0,x,y,0)};
             P_xz={EM.Er( t0,x,0,z),EM.Ez( t0,x,0,z),EM.B_theta( t0,x,0,z)};
             P_yz={EM.Er( t0,0,y',z),EM.Ez( t0,0,y',z),EM.B_theta( t0,0,y',z)};
             figure('Name','xy-plane','NumberTitle','off')
             for i_iter=1:3
                subplot(1,3,i_iter)
                h=imagesc(x./C.lambda0,y./C.lambda0,real(P_xy{i_iter}))
                xlabel('x')
                ylabel('y')
                set(gca,'YDir','normal')
                title(name_arr{i_iter})
             end
             
           figure('Name','xz-plane','NumberTitle','off')
            for i_iter=1:3
                subplot(1,3,i_iter)
                h=imagesc(x./C.lambda0,z./C.lambda0,real(P_xz{i_iter}))
                xlabel('x')
                ylabel('z')
                set(gca,'YDir','normal')
                title(name_arr{i_iter})
            end

          % figure('Name','yz-plane','NumberTitle','off')
          %   for i_iter=1:3
          %       subplot(1,3,i_iter)
          %       h=imagesc(y./C.lambda0,z./C.lambda0,real(P_yz{i_iter}))
          %       xlabel('y')
          %       ylabel('z')
          %       set(gca,'YDir','reverse')
          %       title(name_arr{i_iter})
          %    end
          % 

        end