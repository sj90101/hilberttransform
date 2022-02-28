function [x,w,hf,kk,tt]=adappht2(ff)
% periodic Hilbert transform on adaptive grid
%
% the matrix-vector product is computed directly, which should be replaced
% by a fast algorithm.
%
% use singular and nearly singular quadrature
% performance about the same as the simple quadrature, but much slower.
%
%
% the problem could be in the adaptive refinement function which will
% result in forever refinement, when the precision is set too high,
% at the point closest to a pole due to 
% a reason that is not clear
%
% last modified by Shidong Jiang on 12/21/2020
%
%
pi2=2*pi;
% use adapchunk for adaptive refinement
k = 14;
% adapchunk2 generates level-restricted adaptive refinement, that is,
% l_i/l_{i+1} is in [1/2,2], where l_i is the length of the ith
% subinterval.
[tt,nchunk] = adapchunk4(@(t) ff(t),k);
nchunk
%plot(tt,0*tt,'.')
kk = k+4;
N = kk*nchunk;
x=zeros(N,1);
w=zeros(N,1);

[xs,ws,U,V]=legeexps(kk);

h = diff(tt)/2;
for i =1:nchunk
    ind = (i-1)*kk+1:i*kk;
    x(ind) = tt(i) + h(i)*(xs+1);
    w(ind) = ws*h(i);
end
fvals = ff(x);
w=w/2/pi;
sum(w)-1

hf=zeros(N,1);

tx = tan(x/2);

S = CauchyC(xs,kk);
S = S*U;

u = zeros(kk,1);

for i=1:nchunk
  iind = (i-1)*kk+1:i*kk;
  ti = tx(iind);
%  xi =  x(iind);
  fi = fvals(iind);
  
  im1=i-1;
  if i==1
      im1=nchunk;
  end
  
  ip1=i+1;
  if i==nchunk
      ip1=1;
  end
  
  for j=1:nchunk
    jind = (j-1)*kk+1:j*kk;
    fj = fvals(jind);
    wj =     w(jind);
    tj =    tx(jind);
%    xj =     x(jind);
    if j == i
%         for m=1:kk
%             %b = (1+tj*ti(m)).*(xj-xi(m))./(tj-ti(m));
%             %b = (xj-xi(m))./tan((xj-xi(m))/2);
%             b = h(j)*(xs-xs(m))./tan(h(j)*(xs-xs(m))/2);
%             b(m) = 2;
%             %u(m) = S(m,:)*U*(b.*fj);
%             u(m) = S(m,:)*U*(b.*(fj-fi(m)));
%         end
        F = h(j)*(xs'-xs)./tan(h(j)*(xs'-xs)/2);
        F(1:kk+1:end) = 2;
        if h(j)<1e-2/2
            D  = h(j)*(xs'-xs);
            D2 = D.*D;
            D4 = D2.*D2;
            D6 = D2.*D4;
            D8 = D4.*D4;
            F = 2*ones(kk)-D2/6-D4/360-D6/15120-D8/604800;
        end
        
        F = F.*(fj.'-0*fi);
        u = sum(S.*F,2);
        hf(iind) = hf(iind) + u/pi2;
    elseif j==im1 || j==ip1
%         if im1 == nchunk && j==im1
%             xi1 = xi+pi2;
%         elseif ip1 == 1 && j==ip1
%             xi1 = xi-pi2;
%         else
%             xi1 = xi;
%         end
%         targ = (xi1-(tt(j)+tt(j+1))/2)/h(j);
        if j==im1
            targ = 1+h(i)/h(j)*(1+xs);
        elseif j==ip1
            targ = -1+h(i)/h(j)*(-1+xs);
        end
        A = CauchyC(targ,kk);
%         for m=1:kk
%             %b=(1+tj*ti(m)).*(xj-xi1(m))./(tj-ti(m));
%             if j==ip1
%                 xji = h(j)*(xs+1)-h(i)*(xs(m)-1);
%             elseif j==im1
%                 xji = h(j)*(xs-1)-h(i)*(xs(m)+1);
%             end
%             b = xji./tan(xji/2);
%             %b=(xj-xi1(m))./tan((xj-xi(m))/2);
%             %c=U*(b.*fj);
%             c=U*(b.*(fj-fi(m)));
%             u(m) = A(m,:)*c;
%         end
        A = A*U;
        if j==ip1
            Xij = h(j)*(xs'+1)-h(i)*(xs-1);
        elseif j==im1
            Xij = h(j)*(xs'-1)-h(i)*(xs+1);
        end
        F = fj.'-0*fi;
        u = sum(A.*F.*Xij./tan(Xij/2),2);
        %u = (F./tan(Xij/2))*ws*h(j);
        hf(iind) = hf(iind) + u/pi2;       
    else
        u = ((1+ti*tj')./(tj'-ti).*(fj.'-0*fi))*ws*h(j);
        hf(iind) = hf(iind) + u/pi2;
    end
  end
end

end
%
%
%
function A=CauchyC(x,Ng)
% return a matrix  n x Ng matrix A with 
% a_{ij} = \int_{-1}^1 p_{j-1}(t)/(t-x_i) dt, where
% p_{j-1} is the Legendre polynomial of degree j-1,
% x_i is the ith target node.

A = zeros(length(x),Ng);

A(:,1) = log(abs((1-x)./(x+1)));

A(:,2) = 2 + x.*A(:,1);

for k=1:Ng-2
   A(:,k+2) = ( (2*k+1)*x.*A(:,k+1)-k*A(:,k) )/(k+1);
end

end
%
%
%

