clear all
close all
clc

%% Define problem
continuity_rms_check = 20;
n_points = 21;
dom_length = 1;
h = dom_length/(n_points-1);
x = 0:h:dom_length;
y = 0:h:dom_length;
dt = 0.05; % Physical time advancement
tau = 0.005; % Dual timestep
Re = 50;
delta = 10;
omega = pi/6;
time_val = 0;
final_time = 2*pi/omega;
dampening = 0.8;

%% Init variables
%Final collocated variables (unknown size)
u_unsteady = 0;
v_unsteady = 0;
p_unsteady = 1;

%Staggered variables (w.r.t. pseudo-time)
u(n_points+1, n_points) = 0;
v(n_points, n_points+1) = 0;
p(n_points+1, n_points+1) = 1;
u(1,:)=2; % BC

u_new(n_points+1, n_points) = 0;
v_new(n_points, n_points+1) = 0;
p_new(n_points+1, n_points+1) = 1;
u_new(1,:)=2; % BC

%Staggered variables (w.r.t. physical-time)
u_physical_old(n_points+1, n_points) = 0;
v_physical_old(n_points, n_points+1) = 0;
u_physical_old(1, :) = 1; % BC
% Don't need p_physical, since they're not necessary for momentum equations

%% Solve GEs
sol_index = 1;

while time_val < final_time
  continuity_rms = 1;
  continuity_rms_tol = 1e-4;
  iters = 0;
  disp(['Solving for time = ' num2str(time_val) 's'])

  % Pseudo-time solver
  while continuity_rms > continuity_rms_tol

    for i = 2:n_points - 1
      for j = 2:n_points - 1
        % x-mom : Interior
        unsteady = (u(i,j) - u_physical_old(i,j))/dt;
        pressure = -(p(i,j+1)-p(i,j))/h;
        diffusion = (1/Re) * (1/(h*h)) * ( (u(i, j+1) - 2*u(i, j) + u(i, j-1)) + (u(i+1, j) - 2*u(i, j) + u(i-1, j)) );
        convec_x = (1/h) * (1/4) * ( (u(i, j) + u(i, j+1))^2 - (u(i, j) + u(i, j-1))^2 );
        convec_y = (1/h) * (1/4) * ( (u(i, j) + u(i-1, j))*(v(i-1, j) + v(i-1, j+1)) - (u(i, j) + u(i+1, j))*(v(i, j) + v(i, j+1)) );
        RHS = -unsteady + diffusion - convec_x - convec_y + pressure;
        u_new(i, j) = u(i, j) + dampening * tau * RHS;

        % y-mom : Interior
        unsteady = (v(i,j) - v_physical_old(i,j))/dt;
        pressure = -(1/h) * ( p(i+1, j) - p(i,j) ); % swap?
        diffusion = (1/Re) * (1/(h*h)) * ( (v(i+1, j) - 2*v(i, j) + v(i-1, j)) + (v(i, j+1) - 2*v(i, j) + v(i, j-1)) );
        convec_y = (1/h) * (1/4) * ( (v(i, j) + v(i - 1, j))^2 - (v(i, j) + v(i+1, j))^2 );
        convec_x = (1/h) * (1/4) * ( (u(i, j) + u(i+1, j))*(v(i, j) + v(i, j+1)) - (u(i, j-1) + u(i+1, j-1))*(v(i, j) + v(i, j-1)) );
        RHS = -unsteady + diffusion - convec_x - convec_y + pressure;
        v_new(i, j) = v(i, j) + dampening * tau * RHS;
      endfor
    endfor

    % x-mom : Edge
    for j = 2:n_points - 1
      i = n_points;
      unsteady = (u(i,j) - u_physical_old(i,j))/dt;
      pressure = -(p(i,j+1)-p(i,j))/h;
      diffusion = (1/Re) * (1/(h*h)) * ( (u(i, j+1) - 2*u(i, j) + u(i, j-1)) + (u(i+1, j) - 2*u(i, j) + u(i-1, j)) );
      convec_x = (1/h) * (1/4) * ( (u(i, j) + u(i, j+1))^2 - (u(i, j) + u(i, j-1))^2 );
      convec_y = (1/h) * (1/4) * ( (u(i, j) + u(i-1, j))*(v(i-1, j) + v(i-1, j+1)) - (u(i, j) + u(i+1, j))*(v(i, j) + v(i, j+1)) );
      RHS = -unsteady + diffusion - convec_x - convec_y + pressure;
      u_new(i, j) = u(i, j) + dampening * tau * RHS;
    endfor

    % y-mom : Edge
    for i = 2:n_points - 1
      j=n_points;
      unsteady = (v(i,j) - v_physical_old(i,j))/dt;
      pressure = -(1/h) * ( p(i+1, j) - p(i,j) );
      diffusion = (1/Re) * (1/(h*h)) * ( (v(i+1, j) - 2*v(i, j) + v(i-1, j)) + (v(i, j+1) - 2*v(i, j) + v(i, j-1)) );
      convec_y = (1/h) * (1/4) * ( (v(i, j) + v(i - 1, j))^2 - (v(i, j) + v(i+1, j))^2 );
      convec_x = (1/h) * (1/4) * ( (u(i, j) + u(i+1, j))*(v(i, j) + v(i, j+1)) - (u(i, j-1) + u(i+1, j-1))*(v(i, j) + v(i, j-1)) );
      RHS = -unsteady + diffusion - convec_x - convec_y + pressure;
      v_new(i, j) = v(i, j) + dampening * tau * RHS;
    endfor

    % x-mom : Boundary
    u_new(1,:) = 2*cos(omega*time_val) - u_new(2,:);
    u_new(n_points+1, :) = -u_new(n_points,:);
    u_new(2:n_points,1) = 0;
    u_new(2:n_points, n_points) = 0;

    % y-mom: Boundary
    v_new(:, 1) = -v_new(:, 2);
    v_new(:, n_points + 1) = -v_new(:, n_points);
    v_new(1, 2:n_points) = 0;
    v_new(n_points, 2:n_points) = 0;

    % Continuity eq. : Interior
    for i = 2:n_points
      for j = 2:n_points
        p_new(i, j) = p(i, j) - delta*tau*(1/h)*( u_new(i, j) - u_new(i, j-1) + v_new(i, j) - v_new(i-1,j) );
      endfor
    endfor

    % Continuity eq. : Boundary
    p_new(1, :) = p_new(2, :);
    p_new(n_points + 1, :) = p_new(n_points, :);
    p_new(:, 1) = p_new(:, 2);
    p_new(:, n_points + 1) = p_new(:, n_points);

    % Monitor continuity_rms every n-many timesteps
    if(rem(iters, continuity_rms_check)) == 0
      continuity_rms = 0;
      sum_sq = 0;
      for i = 2:n_points - 1
        for j = 2:n_points - 1
          r = (1/h) * (u_new(i,j) - u_new(i,j-1) + v_new(i,j) - v_new(i-1,j));
          sum_sq = sum_sq + r^2;
        endfor
      endfor
      continuity_rms = sqrt(sum_sq / (n_points-2)^2);
      disp(['Continuity RMSE at pseudo-time step ' num2str(iters) ' = ' num2str(continuity_rms)])
    endif

    u = u_new;
    v = v_new;
    p = p_new;
    iters = iters + 1;

  endwhile

  % Assign old physical time step to newline
  u_physical_old = u_new;
  v_physical_old = v_new;
  time_val = time_val + dt;

  % Record solution
  for i = 1:n_points
    for j = 1:n_points
      u_unsteady(sol_index,i,j) = 0.5*(u(i,j) + u(i+1,j));
      v_unsteady(sol_index,i,j) = 0.5*(v(i,j) + v(i,j+1));
      p_unsteady(sol_index,i,j) = 0.25*(p(i,j) + p(i,j+1) + p(i+1,j) + p(i+1, j+1));
    endfor
  endfor

  sol_index = sol_index + 1;

endwhile

%% PLOT
n_solutions = size(u_unsteady,1);

if n_solutions <= 9
    idx = 1:n_solutions;
else
    idx = round(linspace(1, n_solutions, 9));
end

n_plot = length(idx);

% ---- precompute grid ONCE ----
x_dom = ((1:n_points)-1).*h;
y_dom = 1-((1:n_points)-1).*h;
[X,Y] = meshgrid(x_dom,y_dom);

%% =========================
%  FIGURE 1: u-velocity
%% =========================
figure;

ncols = ceil(sqrt(n_plot));
nrows = ceil(n_plot / ncols);

count = 1;

for k = 1:n_plot

    i = idx(k);

    subplot(nrows, ncols, count);

    u_sample = squeeze(u_unsteady(i,:,:));

    contourf(X, Y, u_sample, 21, 'LineStyle', 'none');
    caxis([-1 1]);

    colorbar;
    colormap('jet');

    xlabel('x');
    ylabel('y');

    title(sprintf('u velocity, t = %.3f s', (i-1)*dt));

    count = count + 1;

end

%% =========================
%  FIGURE 2: v-velocity
%% =========================
figure;

count = 1;

for k = 1:n_plot

    i = idx(k);

    subplot(nrows, ncols, count);

    v_sample = squeeze(v_unsteady(i,:,:));

    contourf(X, Y, v_sample, 21, 'LineStyle', 'none');
    caxis([-1 1]);

    colorbar;
    colormap('jet');

    xlabel('x');
    ylabel('y');

    title(sprintf('v velocity, t = %.3f s', (i-1)*dt));

    count = count + 1;

end

%% =========================
%  FIGURE 3: pressure
%% =========================
figure;

count = 1;

for k = 1:n_plot

    i = idx(k);

    subplot(nrows, ncols, count);

    % pressure is already cell-centered
    p_sample = squeeze(p_unsteady(i,:,:));

    contourf(X, Y, p_sample, 21, 'LineStyle', 'none');

    colorbar;
    colormap('jet');

    xlabel('x');
    ylabel('y');

    title(sprintf('Pressure, t = %.3f s', (i-1)*dt));

    count = count + 1;

end
