function t_windown_Fourier(C,EM,t,Et,r,f_peak,save_str)

f0=EM.OM_eff/(2*pi);

%gaussian
win_para=5;
t_win=win_para/(2*pi*f_peak);
t_win_shift=(1/(win_para*10))*t_win;
t_range=3*pi/EM.OM_eff;
N_t=fix((2*t_range)/t_win_shift);

%the Fourier resolution is the same as the entire long t array
dt=t(2)-t(1);
df=1/dt/length(t);
f_limit=length(t).*df/2;
f_arr=linspace(-f_limit,f_limit,length(t));

N_half=fix(length(t)/2)+1;
N_f=length(f_arr(N_half:end));

t_plot=zeros(1,N_t);


Et_xyz = figure;
legend_text=[];
J_name={'x','y','z'};
for i_iter=[1,2,3]
            J=Et(i_iter,:);
            if(sum(J)~=0)
            scan_mat=zeros(N_f,N_t);
            for scan_iter=1:N_t
  
                t_location=t(abs(J)==max(abs(J)))-t_range+scan_iter.*t_win_shift;
                t_plot(scan_iter)=t_location(1);
                N_win=fix(t_win/dt);

                %-------------------------
                %blackman window  
                %-------------------------
               % filter_temp=0.42-0.5*cos(2*pi*(t-t_location-t_win/2)/(t_win))+0.08*cos(4*pi*(t-t_location-t_win/2)/(t_win));
                % filter_win(win_p)=filter_temp(win_p);
               %---------------------------------------
               %or a super gaussian window
               %----------------------------------------
                filter_temp=exp(-((t-t_location).^2./(t_win/2).^2).^1);
                filter_win=filter_temp;
                %----------------------------------------
                %hamming window
                %----------------------------------------
                % filter_temp=0.54-0.46*cos(2*pi*(t-t_location-t_win/2)/(t_win));
                % filter_win(win_p)=filter_temp(win_p);
            
            
                temp=fftshift(fft(ifftshift(J.*filter_win)))./(length(t)*df);
                %normalized the energy to be the same as t domain
                scan_mat(:,scan_iter)=temp(N_half:end);
       
        
            end
                figure
                %h=surf(t_plot./1e-15,f_arr(N_half:end)./f0,(abs(scan_mat)));
                h=surf(t_plot./1e-15,f_arr(N_half:end).*(2*pi*C.hbar)./C.e,(abs(scan_mat)));
                box on
                xlabel('Time (fs)')
                view(2);%shading interp; 
                colormap('jet')
                %set(gca,'ColorScale','log')
                ylabel('Energy (eV)')
                t_c=1e15*t(abs(J)==max(abs(J)));
                xlim([-pi*1e15/EM.OM_eff+t_c,t_c+pi*1e15/EM.OM_eff])
                ylim([0,30])
                set(h,'LineStyle','none')
                title(['Linear color scale '  J_name{i_iter} ])
                hold on
                yyaxis right
                plot(t./1e-15,real(J),'w','LineWidth',2)
    
                % if(length(r)>1)
                % hold on
                % %input norm
                % r_norm=max(J).*r(i_iter,:)./max(r(i_iter,:));
                % plot(t/1e-15,r_norm,'w--')
                % legend('trajectory ')
                % end
                savefig(gcf,[save_str  J_name{i_iter}  '_tf.fig'])
 
                figure(Et_xyz);
                hold on
                plot(t./1e-15,real(J),'LineWidth',2)
                legend_text=[legend_text; J_name{i_iter} ];
                end
end
figure(Et_xyz);
savefig(gcf,[save_str  J_name{i_iter}  '_Et_xyz.fig'])
legend(legend_text)
end