function [nodes,whts,u,v] = legeexps(n)
% returns Legendre nodes and weights, 
% matrix u converting function values at Legendres nodes to Legendre
% expansion coefficients,
% and matrix v converting Legendre expansion coefficients to function
% values at Legendre nodes.
[nodes, whts]=legewhts(n);

if nargout < 3
    return
end

% u=zeros(n);
% 
% for i=1:n
%     u(:,i)=legepols(nodes(i),n-1);
% end
% 
% v=u';
% 
% for i=1:n
%     d=(2*i-1)/2;
%     for j=1:n
%         u(i,j)=v(j,i)*whts(j)*d;
%     end
% end

% Vectorized version
v=legepols(nodes,n-1);
d=(1:n)-1/2;
u=(d.*v.*whts).';

end

