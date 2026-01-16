function [ bounded_vals ] = bound( orig_vals,min_val,max_val )
%BOUND Sets a lower bound min_val and an upper bound max_val.
%   Detailed explanation goes here


bounded_vals = min(max(orig_vals,min_val),max_val);

end

