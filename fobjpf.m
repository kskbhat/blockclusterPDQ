function [fun] = fobjpf(X,H,U,V,b1,b2)
[n,p]=size(X);
[k,c]=size(H);
fun = 0;
for i = 1:n
    for j = 1:p
        for g = 1:k
            for h = 1:c
                fun = fun + ((X(i,j)-H(g,h))^2)*(((1-b1)/(1+b1)).*U(i,g)^2+(2*b1/(1+b1))*U(i,g))*(((1-b2)/(1+b2))*V(j,h)^2+(2*b2/(1+b2))*V(j,h));
            end
        end
    end
end