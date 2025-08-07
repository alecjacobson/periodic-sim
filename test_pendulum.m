
n = 20;
X = linspace(0,1,n)';
X(:,2) = 0;
E = [1:n-1;2:n]';

plot_edges(X,E,'-ob','LineWidth',1);
axis equal;
axis([-1 1 -0.25 1]);

% E(x) = ∑ᵢⱼ ( ‖xᵢ-xⱼ‖ - ‖Xᵢ-Xⱼ‖ )²
% E(x) = ∑ᵢⱼ min_(‖dᵢⱼ‖=1) ( (xᵢ-xⱼ) - ℓᵢⱼ dᵢⱼ )²

R = edge_lengths(X,E);
k = 1e8;
K = sqrt(k)*(R.^-0.5);
M = sparse(E,E,[K K]/2,n,n);
s = size(E,1);
A = sparse(E,[1:s;1:s]',[K,-K],n,s);
L = A*A';
J = A*diag(sparse(K));

% min_x E(x) + 1/8h² ‖x - 2 x₀ + x₁‖²_M  - x₀ g

g = repmat([0 -9.8],n,1);


h = 4/300;
b = 1;
bc = X(b,:);

nt = 144;
x = X;
xx = repmat(x,[1 1 nt]);


% just looping over forward sim is not enough because temporally neighboring
% timesteps also reference x. These need to be included as terms


CM = oklab2rgb([0.74*ones(1,(size(xx,3)+1));0.125*[cos((1:(size(xx,3)+1))/(size(xx,3)+1)*2*pi);sin((1:(size(xx,3)+1))/(size(xx,3)+1)*2*pi)]]');
CM = CM(1:end-1,:);

for meta = 1
  if meta <=2
    mqwf = [];
  end
  for outer = 1:nt
    xm2 = xx(:,:,mod(outer-2+nt-1,nt)+1);
    xm1 = xx(:,:,mod(outer-1+nt-1,nt)+1);
    xp2 = xx(:,:,mod(outer+2+nt-1,nt)+1);
    xp1 = xx(:,:,mod(outer+1+nt-1,nt)+1);
    
    if meta == 1
      x = xm1;
    else
      x = xx(:,:,outer);
    end
    for inner = 1:30
    
      D = x(E(:,1),:) - x(E(:,2),:);
      D = D.*R./sqrt(sum(D.^2,2));
    
      % min 
      %  xᵢ
      MM = 1/(h^2)*M;
      if meta == 1
        A = (L   + MM);
        % x = (2 x₋₁  - x₋₂)
        % x = (x₋₁ + (x₋₁- x₋₂)
        % x = (x₋₁ + ẋ₋₁)
        B = -J*D + MM*(-2*xm1+xm2) - M*g;
      else
        %A = (L   + 6*MM);
        %% 6x = (-x₋₂ + 4x₋₁ + 4x₊₁ - x₊₂)
        %B = -J*D + MM*(+xm2-4*xm1-4*xp1+xp2) - M*g;
        A = (L   + MM              + 4*MM + MM);
        B = -J*D + MM*(-2*xm1+xm2) + 4*MM*( -(xp1+xm1)/2 ) + MM*(-2*xp1+xp2);
      end
      [x,mqwf] = min_quad_with_fixed( ...
        0.5*A, ...
        B, ...
        b,bc,[],[],mqwf);
    end

    if meta>1 && outer == 1
      clf;
      hold on;
      tsurf( ...
        reshape(permute(E + permute((0:nt-1)*size(xx,1),[1 3 2]),[1 3 2]),[],2), ...
        reshape(permute(xx,[1 3 2]),[],2), ...
        'FaceVertexCData', ...
          reshape(permute(repmat(permute(CM,[3 2 1]),[size(xx,1),1,1]),[1 3 2]),[],3), ...
        'EdgeColor','flat','LineWidth',1);
      %plot_edges(x,E,'-ob','LineWidth',1);
      hold off;
      axis equal;
      axis([-1 1 -1.25 0]);
      title(sprintf('meta: %d, outer: %d, inner: %d',meta,outer,inner),'FontSize',30);
      yy = xx;
      yy(:,:,outer) = x;
      spacetime_energy(yy,E,R,k,h,M,g)
      drawnow;
    end

    xx(:,:,outer) = x;
  end
end
%
%%error
%%y = reshape(permute(xx,[1 3 2]),[],2);
%%for outer = 1:f
%%end
%%A = (L   + MM              + 4*MM + MM);
%%B = -J*D + MM*(-2*xm1+xm2) + 4*MM*( -(xp1+xm1)/2 ) + MM*(-2*xp1+xp2);


%for meta = 1:2;for outer = 1:size(xx,3); plot_edges(xx(:,:,outer),E,'-ob','LineWidth',1); axis equal; axis([-1 1 -1.25 0.5]);drawnow;end;end

%load('xx.mat');
f = spacetime_energy(xx,E,R,k,h,M,g);

xb = 0.5*(xx(:,:,1) + xx(:,:,end/2).*[-1 1]);
xx(:,:,[1 end/2]) = cat(3,xb,xb.*[-1 1]);

y = reshape(permute(xx,[1 3 2]),[],2);
vec = @(x) reshape(x,[],1);
inprod = @(x,y,M) sum(vec(M*x).*y(:));
inprodsqr = @(x,M) inprod(x,x,M);
MM = repdiag(M,size(xx,3));
ff = 0;
for t = 1:size(xx,3)
  x = y((t-1)*size(xx,1)+(1:size(xx,1)),:);
  f = f + spring_energy(x,E,R,k);
end
ff = ff - inprod(y,repmat(g,size(xx,3),1),MM);
nt = size(xx,3);
SI = repmat(1:nt,5,1)';
SJ = mod(SI + [-2 -1 0 1 2] + nt - 1, nt) + 1;
S = sparse(SI,SJ,repmat([1 -4 6 -4 1],nt,1),nt,nt);
SM = kron(S,M);
ff = ff + 1/2/h^2*inprodsqr(y,SM);

A = repdiag(L,nt) + 1/h^2*SM;
% bending
Lcot = cotmatrix(X,E);
%Abend = 1e1*repdiag(Lcot'*M*Lcot,nt);
Abend = 1e-1*repdiag((Lcot(2:end-1,:)'*M(2:end-1,2:end-1)*Lcot(2:end-1,:)),nt);
A = A + Abend;
EE = reshape(permute(E + permute((0:nt-1)*size(xx,1),[1 3 2]),[1 3 2]),[],2);
RR = repmat(R,nt,1);
JJ = repdiag(-J,nt);
bb = (0:nt-1)*size(xx,1)+b; 
bb = union(bb,1:size(xx,1));
bb = union(bb,((nt/2)-1)*size(xx,1)+(1:size(xx,1)));
%bb = union(bb,ceil(nt*0.25)*size(xx,1)+(1:size(xx,1)));
%bb = union(bb,ceil(nt*0.75)*size(xx,1)+(1:size(xx,1)));

tsh = tsurf(EE,y, ...
  'FaceVertexCData', ...
    reshape(permute(repmat(permute(CM,[3 2 1]),[size(xx,1),1,1]),[1 3 2]),[],3), ...
  'EdgeColor','flat','LineWidth',1);
axis equal;
drawnow;
pause

mqwf = [];
for inner = 1:300000
  DD = y(EE(:,1),:) - y(EE(:,2),:);
  DD = DD.*RR./sqrt(sum(DD.^2,2));
  B = JJ*DD - Abend*repmat(X,nt,1);
  [y,mqwf] = min_quad_with_fixed(0.5*A,B,bb,y(bb,:),[],[],mqwf);
  yy = permute(reshape(y,[size(xx,1) size(xx,3) size(xx,2)]),[1 3 2]);
  if mod(inner,1000) == 1
  tsh.Vertices = y;
  drawnow
  end
  
end



function [f,ff] = spacetime_energy(xx,E,R,k,h,M,g)
  nt = size(xx,3);
  f = 0;
  % Frobenious ‖x‖²_M
  vec = @(x) reshape(x,[],1);
  inprod = @(x,y,M) sum(vec(M*x).*y(:));
  inprodsqr = @(x,M) inprod(x,x,M);
  for t = 1:size(xx,3)
    x = xx(:,:,t);
    xm2 = xx(:,:,mod(t-2+end-1,end)+1);
    xm1 = xx(:,:,mod(t-1+end-1,end)+1);
    f = f + spring_energy(x,E,R,k);
    f = f + 1/2/h^2*inprodsqr(x-2.*xm1+xm2,M);
    f = f - inprod(x,g,M);
  end


end

function f = spring_energy(x,E,R,k)
  r = edge_lengths(x,E);
  f = sum(k.*(r-R).^2);
end



