 function P_vortex_2D(obj,EM,C)
             x=linspace(-25*C.lambda0,25*C.lambda0,400);
             y=linspace(-20*C.lambda0,20*C.lambda0,400)';
             z=linspace(-10*C.lambda0,10*C.lambda0,800)';
             t0=0*C.lambda0/8/C.c;
             name_arr={'xy-plane','xz-plane'};
             P_xy={EM.Ex(t0,x,y,0),EM.Ex(t0,x,0,z)};
             figure('Name','vortex','NumberTitle','off')
          
                subplot(2,3,1)
                h=imagesc(x./C.lambda0,y./C.lambda0,angle(P_xy{1}))
                xlabel('x/\lambda_0')
                ylabel('y/\lambda_0')
                set(gca,'YDir','normal')
   
                colorbar 
                title(name_arr{1})
                subplot(2,3,2)
                h=imagesc(x./C.lambda0,y./C.lambda0,abs(P_xy{1}))
                xlabel('x/\lambda_0')
                ylabel('y/\lambda_0')
                colormap(gca,hot)
                set(gca,'YDir','normal')
                title(name_arr{1})
                
                subplot(2,3,3)
           
                h=imagesc(x./C.lambda0,y./C.lambda0,real(P_xy{1}))

                xlabel('x/\lambda_0')
                ylabel('y/\lambda_0')
                set(gca,'YDir','normal')
                title(name_arr{1})

                subplot(2,3,4)
                temp=(angle(P_xy{2}));
                %temp=(real(P_xy{2}));
               % temp(fix(length(x)/2):end,:)=2*pi+temp(fix(length(x)/2):end,:);
                h=imagesc(x./C.lambda0,z./C.lambda0,temp)
                xlabel('x/\lambda_0')
                ylabel('z/\lambda_0')
                colorbar 
                set(gca,'YDir','normal')
                title(name_arr{2})
                subplot(2,3,5)
                h=imagesc(x./C.lambda0,z./C.lambda0,abs(P_xy{2}))
                xlabel('x/\lambda_0')
                ylabel('z/\lambda_0')
                colormap(gca,hot)
                set(gca,'YDir','normal')
                title(name_arr{2})
                
                subplot(2,3,6)
                h=imagesc(x./C.lambda0,z./C.lambda0,real(P_xy{2}))
                xlabel('x/\lambda_0')
                ylabel('z/\lambda_0')
                colorbar 
                set(gca,'YDir','normal')
                title(name_arr{2})
             
             
        end