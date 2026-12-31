
function u_hat = SC_decoder(l,K,Q)

    N = length(l);
    n = log2(N);

    % Frozen bit positions
    frozen = Q(1:end-K);
    is_frozen = false(1,N);
    is_frozen(frozen) = true;

    % Memory-efficient LLR and partial-sum arrays
    L = cell(1,n+1);
    S = cell(1,n+1);

    for d = 0:n
        L{d+1} = zeros(1,N/2^d);
        S{d+1} = zeros(1,N/2^d);
    end

    L{1} = l(:).';

    % Estimated source bits
    u_hat = zeros(1,N);

    % Min-sum operations
    f = @(a,b) (1-2*(a<0)).* ...
               (1-2*(b<0)).* ...
               min(abs(a),abs(b));

    g = @(a,b,c_val) b+(1-2*c_val).*a;

    % Tree traversal parameters
    node = 0;
    depth = 0;

    % Node states along the active path
    ns = zeros(1,n+1);

    while true

        temp = N/2^depth;

        % Leaf node: bit decision
        if depth == n

            idx = node+1;

            if is_frozen(idx)
                u_hat(idx) = 0;
            else
                u_hat(idx) = double(L{depth+1}(1)<0);
            end

            S{depth+1} = u_hat(idx);

        % Internal node
        else

            L0 = L{depth+1};

            a = L0(1:temp/2);
            b = L0(temp/2+1:end);

            % Visit left child
            if ns(depth+1) == 0

                L{depth+2} = f(a,b);

                ns(depth+1) = 1;

                node = 2*node;
                depth = depth+1;

                ns(depth+1) = 0;

                continue;

            % Visit right child
            elseif ns(depth+1) == 1

                c_val = S{depth+1}(1:temp/2);

                L{depth+2} = g(a,b,c_val);

                ns(depth+1) = 2;

                node = 2*node+1;
                depth = depth+1;

                ns(depth+1) = 0;

                continue;

            % Combine partial sums
            else

                left_part = S{depth+1}(1:temp/2);
                right_part = S{depth+1}(temp/2+1:end);

                S{depth+1} = ...
                    [mod(left_part+right_part,2), ...
                     right_part];

            end
        end

        % Root node completed
        if depth == 0
            break;
        end

        % Pass partial sums to the parent node
        if mod(node,2) == 0

            % Left child
            S{depth}(1:temp) = S{depth+1};

        else

            % Right child
            S{depth}(temp+1:2*temp) = S{depth+1};

        end

        % Move back to the parent
        node = floor(node/2);
        depth = depth-1;

    end

end
