% The goal here is to do root condition analysis for the characteristic
% polynomial of the fractional ODE solver 

close all
clear all

set(groot,'defaultLineLineWidth',1.5)
set(groot,'defaultAxesFontSize',16)
set(groot,'DefaultAxesFontWeight','bold');
set(groot,'defaultAxesTitleFontSizeMultiplier',1.33)
set(groot,'defaultAxesTitleFontWeight','bold')

filepath = "..\Results\Stability\";

bool_save = true;

lambda = 1;

tf = 1;
stcl_max = 7;
Ns = round(logspace(log10(2^4),log10(2^10),15)); %2.^(4:12)+1; %[64 128 256 512 1024 1536 2048 3072 4096 6144 8192] + 1; %1+round(logspace(1.3,3,10)); %
hs = tf./(Ns);
als = [0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.99,0.999]; %[1/2]; %
N_stcl_szs = 10;
max_roots = zeros(size(Ns,2),size(als,2),N_stcl_szs);
w_sums = zeros(size(Ns,2),size(als,2),N_stcl_szs);

for iN = 1:size(Ns,2)
    N = Ns(iN);
    h = hs(iN);
    t = 0:h:tf;

    stcl_szs = ceil(linspace(8,N+1,N_stcl_szs));

    for ial = 1:size(als,2)
        al = als(ial);

        % figure
        % hold on
        % plot(-1:0.01:1,sqrt(1-(-1:0.01:1).^2),'-k',...
        %          'DisplayName','')
        % plot(-1:0.01:1,-sqrt(1-(-1:0.01:1).^2),'-k',...
        %          'DisplayName','')
        % plot([0,0],[-1,1],'-')
        % l_plots = [];
        
        %calulate weights
        stcl_bp = 1:stcl_max;                   % Base point stencil
        t_bp = t(stcl_bp);                      % Base point stencil nodes
        cwbp = EC_weights(-1,h,t_bp);           % Base point stencil weights
        cwep = fliplr(EC_weights(al,h,t_bp));   % Eval point stencil weights


        for istcl_sz = 1:size(stcl_szs,2)
            
            if iN>1
                istcl_sz = size(stcl_szs,2);
            end

            i = stcl_szs(istcl_sz);

            stcl_ep = i-stcl_max+1:i;
            x = t(1:i);
            ep = x(end);

            cwtr = -al.*h./((ep-x(2:end-1)).^(al+1));

            weights = zeros(size(x));
            weights(2:end-1) = cwtr;
            weights(1:size(cwbp,2)) = weights(1:size(cwbp,2)) + al*h*cwbp;
            weights(1) = weights(1) -1/(ep^al);
            weights(end-stcl_max+1:end) = weights(end-stcl_max+1:end) + al*h^(-al)*cwep;
            weights(end) = weights(end) + lambda;
            weights = weights./gamma(1-al);


            r = roots(fliplr(weights));
            rz = fzero(@(x) polyval(fliplr(weights),x),1);
            [max_r, i_max] = max(abs(r));
            if (rz-max_r)>2e-14
                error("fzero and roots disagree")
            end
            max_roots(iN,ial,istcl_sz) = max_r;

            %Plot the stability region
            if (al==0.1)||(al==0.5)||(al==0.99)
                th = 0:0.01:(2*pi);
                bdry_pts = h^(al)*polyval(fliplr(weights),exp(complex(0,1).*th))./exp(complex(0,1).*th.*size(weights,2));
                figure
                plot(real(bdry_pts),imag(bdry_pts),'--')
                xline(0); yline(0);
                xlabel("Re(z)")
                ylabel("Im(z)")
                title(sprintf("h = %.4g; \\alpha = %g\n Min intersect w/ pos, real axis = %.1e",...
                      h,al,bdry_pts(1)))
                if bool_save
                    ax = gca();
                    filename = "Figures\Stability\fbqf_stabRegion_N"+num2str(N)+"_a"+num2str(al);
                    exportgraphics(ax,filepath + filename+".eps",'BackgroundColor','none')
                    exportgraphics(ax,filepath + filename+".pdf",'BackgroundColor','none')
                    close
                end
            end

            if iN>1
                break
            end
        end

    end

    max_roots(max_roots==0) = NaN;

    if iN == 1
        figure;
        [X,Y] = meshgrid(t(stcl_szs),als(1:9));
        surf(X,Y,1-abs(reshape(max_roots(iN,1:9,:),size(X))))
        xlabel("t_f")
        ylabel("\alpha")
        zlabel(sprintf("1 - R_1(\\alpha,h)"))
        title("Worst-case spectral radius")
    
        ax = gca();
        ylim([min(als) max(als(1:9))])
        xlim([min(t(stcl_szs)) max(t(stcl_szs))])
        ax.ZAxis.Scale = 'log';
        view(0,90)

        if bool_save
            ax = gca();
            filename = "Figures\Stability\fbqf_stab_root_heatmap_N"+num2str(N);
            exportgraphics(ax,filepath + filename+".eps",'BackgroundColor','none')
            exportgraphics(ax,filepath + filename+".pdf",'BackgroundColor','none')
            close
        end
    end


    % [X,Y] = meshgrid(stcl_szs,als);
    % figure
    % surf(X,Y,abs(1-reshape(max_roots(iN,:,:),size(X))))
    % xlabel("Stencil size")
    % ylabel("\alpha")
    % zlabel("1 - Magnitude of largest root")
    % title(sprintf("ep = %g\n step size = %.4g\n 1 - min largest root = %.3e",...
    %               ep,h,min(min(abs(1-max_roots(iN,:,:))))))
    % 
    % ax = gca();
    % ax.ZAxis.Scale = 'log';


end

%%% Legend entries
if iscell(als)
    for iik = 5:size(als,1)
        ks_cell{iik-4} = als(iik);
    end
else
    ks_cell = num2cell(als(5:end));
end
legend_entries = cellfun(@(x) "\alpha ="+num2str(x),ks_cell,UniformOutput=false);

figure;
plot(hs,1-abs(reshape(max_roots(:,5:end,end),size(Ns,2),size(als,2)-4)))
xlabel("step sizes")
ylabel(sprintf("1 - R_1(\\alpha,h)"))
legend(legend_entries,'Location','best')
title("Worst-case spectral radius, t_f=1")

ax = gca();
ax.XAxis.Scale = 'log';
ax.YAxis.Scale = 'log';
set(gca,'xdir','reverse')%,'xscale','log','zscale','log')
if bool_save
    ax = gca();
    filename = "Figures\Stability\fbqf_stab_root_conv";
    exportgraphics(ax,filepath + filename+".eps",'BackgroundColor','none')
    exportgraphics(ax,filepath + filename+".pdf",'BackgroundColor','none')
    close
end

