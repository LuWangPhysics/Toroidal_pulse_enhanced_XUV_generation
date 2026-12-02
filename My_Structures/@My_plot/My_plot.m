classdef My_plot
    properties
              save_str;
              save_flag;
    end
    methods
              function    obj=save(obj, save_str)
                        obj.save_str=save_str;
                        if isempty(obj.save_str)
                                 obj.save_flag=0;
                        else
                                  obj.save_flag=1;
                        end
              end



        function v_t(obj,v_rel,v,EM,C)
            % gamma_reverse=1./sqrt(1+(u_rel{1}.^2+u_rel{2}.^2+u_rel{3}.^2)/C.c^2); 
            % v_relx=u_rel{1}.*gamma_reverse;
            % v_rely=u_rel{2}.*gamma_reverse;
            % v_relz=u_rel{3}.*gamma_reverse;
            v_relx=v_rel{1};
            v_rely=v_rel{2};
            v_relz=v_rel{3};
            h1=figure
            % plot3(r{1}.*1e6,r{2}.*1e6,r{3}.*1e6, 'LineWidth', 0.6,'Color', [1 0.75 0.75]); 
            % hold on
            subplot(1,2,1)
            plot3(v_relx,v_relz,EM.t_arr*1e15,"LineWidth",0.6,'Color',[111,112,247]./255)
            zlabel('t (fs)')
            xlabel('vx (m/s)')
            ylabel('vz (m/s)')
            %legend('non-reletivistic','relativistic')     
            title('relativistic v x-z')
            box on
             subplot(1,2,2)
            plot3(v_rely,v_relz,EM.t_arr*1e15,"LineWidth",0.6,'Color',[111,112,247]./255)
            zlabel('t (fs)')
            xlabel('vy (m/s)')
            ylabel('vz (m/s)')
            %legend('non-reletivistic','relativistic')     
            title('relativistic v x-z')



             h2=figure

            subplot(1,3,1)
            plot(EM.t_arr*1e15,v_relx,"LineWidth",0.6)
            xlabel('t (fs)')
            ylabel('vx (m/s)')
             subplot(1,3,2)
            plot(EM.t_arr*1e15,v_rely,"LineWidth",0.6)
            xlabel('t (fs)')
            ylabel('vy (m/s)')
            subplot(1,3,3)
            plot(EM.t_arr*1e15,v_relz,"LineWidth",0.6)
            xlabel('t (fs)')
            ylabel('vz (m/s)')

            h3=figure;
            %t_win=60e-15;
            t_win=EM.t_arr(end);%20e-15;
            t_range=(fix(length(EM.t_arr)/2)-fix(t_win/(EM.t_arr(2)-EM.t_arr(1)))):(fix(length(EM.t_arr)/2)+fix(t_win/(EM.t_arr(2)-EM.t_arr(1))));
            c_p=EM.t_arr(t_range)*1e15;
            scatter3(c_p,v_relx(t_range)./C.c, v_relz(t_range)./C.c, 20,c_p, 'filled');
            ylabel('vx/c')
            zlabel('vz/c')
            view(90,0)
            colorbar;
            colormap(jet);
           % clim([-30,30])

            if obj.save_flag==1
                savefig(h1,[obj.save_str 'v1.fig'])
                savefig(h2,[obj.save_str 'v2.fig'])
                savefig(h3,[obj.save_str 'v3.fig'])

            end
                        
        end
       
        %the final remainng velocity
        function v_final(obj,u_rel,EM,C)
            gamma_reverse=1./sqrt(1+(u_rel{1}(:,end).^2+u_rel{2}(:,end).^2+u_rel{3}(:,end).^2)/C.c^2); 
            v_relx=u_rel{1}(:,end).*gamma_reverse;
            v_relz=u_rel{3}(:,end).*gamma_reverse;
            v_rely=u_rel{2}(:,end).*gamma_reverse;
            h=figure
            plot(1:length(v_relx),[v_relx,v_rely,v_relz])
            legend('vx', 'vy','vz')
            ylabel('v (m/s)')
            xlabel('Particle ID')
            title('final velocity relativistic')
            box on
               if obj.save_flag==1
                savefig(h,[obj.save_str 'v_final.fig'])

            end         
        end


        function r_t(obj,v_rel_t,r_rel,r,EM,C)
  
            % h1=figure
            % % plot3(r{1}.*1e6,r{2}.*1e6,r{3}.*1e6, 'LineWidth', 0.6,'Color', [1 0.75 0.75]); 
            % % hold on
            % subplot(1,2,1)
            % plot3(r_rel{1}.*1e6,r_rel{3}.*1e6,EM.t_arr*1e15,"LineWidth",0.6,'Color',[111,112,247]./255)
            % zlabel('t (fs)')
            % xlabel('x (um)')
            % ylabel('z (um)')
            % %legend('non-reletivistic','relativistic')     
            % title('relativistic trajactory x-z')
            % box on
            %  subplot(1,2,2)
            % plot3(r_rel{2}.*1e6,r_rel{3}.*1e6,EM.t_arr*1e15,"LineWidth",0.6,'Color',[111,112,247]./255)
            % zlabel('t (fs)')
            % xlabel('y (um)')
            % ylabel('z (um)')
            % %legend('non-reletivistic','relativistic')     
            % title('relativistic trajactory y-z')
            % box on

         
            v_relz0=v_rel_t{3}(:,1);

            h2=figure
            subplot(1,3,1)
            plot(EM.t_arr*1e15,r_rel{1}.*1e6)
            xlabel('t (fs)')
            ylabel('x (um)')
            subplot(1,3,2)
            plot(EM.t_arr*1e15,r_rel{2}.*1e6)
            xlabel('t (fs)')
            ylabel('y (um)')
            subplot(1,3,3)
            plot(EM.t_arr*1e15,(r_rel{3}-v_relz0.*(EM.t_arr-EM.t_arr(1))).*1e6)
            xlabel('t (fs)')
            ylabel('z (um)')

            if obj.save_flag==1
               % savefig(h1,[obj.save_str 'r1.fig'])
                 savefig(h2,[obj.save_str 'r2.fig'])
            end
        end
                 


    end 
end