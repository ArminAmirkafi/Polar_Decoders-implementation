
function u_hat = SC_decoder_optimized(l,K,Q)

    N = length(l);
    n = log2(N);

    % Frozen bit positions
    is_frozen = false(1,N);
    is_frozen(Q(1:end-K)) = true;

    % the coresponding memories
    
    L = zeros(1,2*N-1);
    S = false(1,2*N-1);

    % Initialize channel LLRs
    L(1:N) = l(:).';

    % Estimated source bits
    u_hat = zeros(1,N);

    % Node states along the active path
    ns = zeros(1,n+1);

    % Tree traversal parameters
    node = 0;
    depth = 0;
    temp = N;

    while true

        % Start address of the current layer
        p = 2*N-2*temp+1;

        % Leaf node
        if depth == n

            idx = node+1;

            if is_frozen(idx)
                u_hat(idx) = 0;
            else
                u_hat(idx) = double(L(p)<0);
            end

            S(p) = logical(u_hat(idx));

        % Internal node
        else

            half = temp/2;

            % Start address of the child layer
            q = p+temp;

            % Visit left child
            if ns(depth+1) == 0

                a = L(p:p+half-1);
                b = L(p+half:p+temp-1);

                % Min-sum f operation
                L(q:q+half-1) = ...
                    (1-2*(a<0)).* ...
                    (1-2*(b<0)).* ...
                    min(abs(a),abs(b));

                ns(depth+1) = 1;

                node = 2*node;
                depth = depth+1;
                temp = half;

                ns(depth+1) = 0;

                continue;

            % Visit right child
            elseif ns(depth+1) == 1

                a = L(p:p+half-1);
                b = L(p+half:p+temp-1);

                c = S(p:p+half-1);

                % g operation
                L(q:q+half-1) = ...
                    b+(1-2*double(c)).*a;

                ns(depth+1) = 2;

                node = 2*node+1;
                depth = depth+1;
                temp = half;

                ns(depth+1) = 0;

                continue;

            % Combine partial sums
            else

                S(p:p+half-1) = xor( ...
                    S(p:p+half-1), ...
                    S(p+half:p+temp-1));

            end

        end

        % Root node completed
        if depth == 0
            break;
        end

        % Start address of the parent layer
        parent_p = p-2*temp;

        % Select the left or right part of the parent
        destination = parent_p+mod(node,2)*temp;

        % Transfer partial sums to the parent
        S(destination:destination+temp-1) = ...
            S(p:p+temp-1);

        % Return to the parent
        node = floor(node/2);
        depth = depth-1;
        temp = 2*temp;

    end

end
