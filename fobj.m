function [fun] = fobj(X,H,U,V,m,l)
[n,p] = size(X);
[k,c] = size(H);
fun = 0;
for i = 1:n
    for j = 1:p
        for g = 1:k
            for h = 1:c
                fun = fun + ((X(i,j)-H(g,h))^2)*(U(i,g)^m)*(V(j,h)^l);
            end
        end
    end
end



    