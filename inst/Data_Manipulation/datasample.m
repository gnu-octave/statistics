## Copyright (C) 2021 Stefano Guidoni <ilguido@users.sf.net>
##
## This file is part of the statistics package for GNU Octave.
##
## This program is free software; you can redistribute it and/or modify it under
## the terms of the GNU General Public License as published by the Free Software
## Foundation; either version 3 of the License, or (at your option) any later
## version.
##
## This program is distributed in the hope that it will be useful, but WITHOUT
## ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
## FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
## more details.
##
## You should have received a copy of the GNU General Public License along with
## this program; if not, see <http://www.gnu.org/licenses/>.

## -*- texinfo -*-
## @deftypefn  {statistics} {@var{y} =} datasample (@var{data}, @var{k})
## @deftypefnx {statistics} {@var{y} =} datasample (@var{data}, @var{k}, @var{dim})
## @deftypefnx {statistics} {@var{y} =} datasample (@dots{}, @var{Name}, @var{Value})
## @deftypefnx {statistics} {[@var{y} @var{idcs}] =} datasample (@dots{})
##
## Randomly sample data.
##
## Return @var{k} observations randomly sampled along dimension @var{dim} of
## @var{data}.  By default, sample along the first dimension whose size is not
## 1, or dimension 1 for scalar data.  An explicit dimension beyond those of
## @var{data} is treated as a singleton dimension.
##
## Output @var{y} is the returned sampled data.  Optional output @var{idcs} is
## the row vector of the indices to build @var{y} from @var{data}.
##
## Additional options are set through pairs of parameter name and value.
## Available parameters are:
##
## @table @code
## @item @qcode{Replace}
## a logical value that can be @code{true} (default) or @code{false}: when set
## to @code{true}, @code{datasample} returns data sampled with replacement.
##
## @item @qcode{Weights}
## a vector of non-negative numbers, at least one of them positive, that sets
## the probability of each element.  It must have the same size as @var{data}
## along dimension @var{dim}.  Elements with an @code{Inf} weight are sampled
## before any other: always when sampling with replacement, first when sampling
## without.  Elements sharing an @code{Inf} weight are equally likely, whereas
## MATLAB draws only the first of them when sampling with replacement.
##
## @end table
##
##
## @seealso{rand, randi, randperm, randsample}
##
## @end deftypefn

function [y, idcs] = datasample (data, k, varargin)

  ## check input
  if ( nargin < 2 )
    print_usage ();
  endif

  ## data: some data, any type, any format but cell
  ## MATLAB compatibility: there are no "table" or "dataset array" types in
  ## Octave
  if (iscell (data))
    error ("datasample: data must be a vector or matrix");
  endif

  ## k, a non-negative integer
  if ((! isnumeric (k) || ! isscalar (k)) || (! (floor (k) == k)) || (k < 0))
    error ("datasample: k must be a non-negative integer scalar");
  endif

  dim = [];
  replace = true;
  weights = [];
  if ( nargin > 2 )
    pair_index = 1;

    if (! ischar (varargin{1}))
      ## it must be dim
      dim = varargin{1};

      ## the (Name, Value) pairs start further
      pair_index += 1;

      ## dim, another positive integer
      if (! isscalar (dim) || ! isreal (dim) || ! isfinite (dim)
          || floor (dim) != dim || dim <= 0)
        error ("datasample: DIM must be a positive integer scalar");
      endif
    endif

    ## (Name, Value) pairs
    while (pair_index < (nargin - 2))
      switch (lower (varargin{pair_index}))
        case 'replace'
          if (! islogical (varargin{pair_index + 1}))
            error ("datasample: expected a logical value for 'Replace'");
          endif
          replace = varargin{pair_index + 1};
        case 'weights'
          weights = varargin{pair_index + 1};
          if (! (isnumeric (weights) && isvector (weights))
              || any (weights < 0 | isnan (weights)) || ! any (weights > 0))
            error (strcat ("datasample: the sampling weights must be a", ...
                           " vector of non-negative values with at least", ...
                           " one positive value."));
          endif
        otherwise
          error ("datasample: unknown property %s", varargin{pair_index});
      endswitch
      pair_index += 2;
    endwhile
  endif

  ## get the size of the population to sample
  if (isempty (dim))
    (dim = find (size (data) != 1, 1)) || (dim = 1);
  endif
  imax = size (data, dim);

  if (isempty (weights))
    ## all elements have the same probability of being chosen
    ## this is easy

    ## with or without replacement
    if (k == 0 && imax == 0)
      idcs = zeros (0, 1);
    elseif (replace)
      idcs = randi (imax, 1, k);
    else
      idcs = randperm (imax, k);
    endif
  else
    ## first check if the weights vector is right
    if (imax != length (weights))
      error (strcat ("datasample: the size of the vector of sampling weights must", " be equal to the size of the sampled data"));
    endif

    ## Integer arithmetic would round the probabilities and saturate their sum
    if (isinteger (weights))
      weights = double (weights);
    endif

    if (replace)
      if (any (isinf (weights)))
        weights_n = cumsum (weights == Inf) / sum (weights == Inf);
      else
        weights_n = cumsum (weights ./ sum (weights));
      endif
      ## Keep the table sorted if rounding already pushed the total above 1.
      weights_n(end) = max (weights_n(end), 1);

      ## Reverse and negate the CDF to find the first cutoff >= each draw.
      idcs = imax + 1 - lookup (-flip (weights_n), -rand (1, k));
    else
      ## complex case
      idcs = zeros (1, k);
      if (k > imax)
        error (strcat ("datasample: K must not exceed the number of", ...
                       " available elements when sampling without replacement."));
      endif
      if (k > sum (weights > 0))
        error (strcat ("datasample: sampling without replacement", ...
                       " requires at least K elements with positive weights."));
      endif

      ## choose k numbers uniformly between 0 and 1
      samples = rand (k, 1);

      for iter = 1 : k
        if (any (isinf (weights)))
          inf_idx = find (isinf (weights));
          idcs(iter) = inf_idx(randi (length (inf_idx)));
        else
          weights_n = cumsum (weights ./ sum (weights));
          weights_n(end) = 1;
          idcs(iter) = find (weights_n >= samples(iter), 1);
        endif

        ## remove the element from the set, i. e. set its probability to zero
        weights(idcs(iter)) = 0;
      endfor
    endif
  endif

  subs = repmat ({':'}, 1, max (ndims (data), dim));
  subs{dim} = idcs;
  y = data(subs{:});

endfunction

%!test
%! x = [11, 22, 33];
%! [y, idcs] = datasample (x, 2, 1, 'Weights', 1);
%! assert_equal (y, [x; x]);
%! assert_equal (idcs, [1, 1]);
%! assert_equal (datasample (x, 0, 1), zeros (0, 3));
%! assert_equal (datasample (x.', 2, 2), [x.', x.']);

%!test
%! x = reshape (1:12, [2, 3, 2]);
%! assert_equal (datasample (x, 2, 4), cat (4, x, x));
%! assert_equal (datasample (x(:,:,1), 2, 3), x(:,:,[1, 1]));

%!test
%! x = reshape (1:6, [1, 3, 2]);
%! y = datasample (x, 2, 'Weights', [0, 1, 0]);
%! assert_equal (y, x(:,[2, 2],:));

## The indices are a row, whichever way they are drawn
%!test
%! x = magic (4);
%! [y, idcs] = datasample (x, 3);
%! assert_equal (size (idcs), [1, 3]);
%! assert_equal (y, x(idcs,:));
%!test
%! x = magic (4);
%! [y, idcs] = datasample (x, 3, 'Replace', false);
%! assert_equal (size (idcs), [1, 3]);
%! assert_equal (y, x(idcs,:));
%!test
%! x = magic (4);
%! [y, idcs] = datasample (x, 3, 2, 'Weights', [1, 2, 3, 4]);
%! assert_equal (size (idcs), [1, 3]);
%! assert_equal (y, x(:,idcs));
%!test
%! x = magic (4);
%! [y, idcs] = datasample (x, 3, 2, 'Weights', [1; 2; 3; 4], ...
%!                         'Replace', false);
%! assert_equal (size (idcs), [1, 3]);
%! assert_equal (y, x(:,idcs));
%!test
%! [y, idcs] = datasample ([1; 2; 3], 0);
%! assert_equal ({y, idcs}, {zeros(0, 1), zeros(1, 0)});
%!test
%! [y, idcs] = datasample ([1; 2; 3], 0, 'Weights', [1, 1, 1]);
%! assert_equal ({y, idcs}, {zeros(0, 1), zeros(1, 0)});
%!test
%! ## No row to index when the sampled dimension is empty
%! [y, idcs] = datasample (zeros (0, 3), 0);
%! assert_equal ({y, idcs}, {zeros(0, 3), zeros(0, 1)});

## some tests
%!error datasample ();
%!error datasample (1);
%!error <data must be a vector or matrix> datasample ({1, 2, 3}, 1);
%!error <datasample: k must be a non-negative integer scalar> ...
%! datasample ([1 2], -1);
%!error <datasample: k must be a non-negative integer scalar> ...
%! datasample ([1 2], 1.5);
%!error <datasample: k must be a non-negative integer scalar> ...
%! datasample ([1 2], [1 1]);
%!error <datasample: k must be a non-negative integer scalar> ...
%! datasample ([1 2], 'g', [1 1]);
%!error <DIM must be a positive integer scalar> datasample ([1 2], 1, -1);
%!error <DIM must be a positive integer scalar> datasample ([1 2], 1, 1.5);
%!error <DIM must be a positive integer scalar> datasample ([1 2], 1, [1 1]);
%!error <Replace> datasample ([1 2], 1, 1, 'Replace', -2);
%!error <datasample: the sampling weights must be a vector of non-negative values with at least one positive value.> ...
%! datasample ([1 2], 1, 1, 'Weights', 'abc');
%!error <datasample: the sampling weights must be a vector of non-negative values with at least one positive value.> ...
%! datasample ([1 2], 1, 1, 'Weights', [1 -2 3]);
%!error <datasample: the sampling weights must be a vector of non-negative values with at least one positive value.> ...
%! datasample ([1 2], 1, 1, 'Weights', ones (2));
%!error <datasample: the sampling weights must be a vector of non-negative values with at least one positive value.> ...
%! datasample ([1 2 3 4 5], 2, 'Weights', [NaN 1 1 1 1]);
%!error <datasample: the sampling weights must be a vector of non-negative values with at least one positive value.> ...
%! datasample ([1 2 3 4 5], 2, 'Weights', [0 0 0 0 0]);
%!error <datasample: the sampling weights must be a vector of non-negative values with at least one positive value.> ...
%! datasample ([1 2 3 4 5], 1, 'Weights', [0 0 0 0 0], 'Replace', false);
%!error <weights must be equal> datasample ([1 2], 1, 1, 'Weights', [1 2 3]);
%!error <datasample: K must not exceed the number of available elements when sampling without replacement.> ...
%! data = 1:5; weights = [0.077846, 0.103765, 0.703748, 0.840937, 0.422901];
%! sampled = datasample (data, 8, 'Weights', weights, 'Replace', false);
%!error <datasample: sampling without replacement requires at least K elements with positive weights.> ...
%! data = 1:5; weights = [1, 0, 1, 0, 0];
%! sampled = datasample (data, 3, 'Weights', weights, 'Replace', false);

%!test
%! dat = randn (10, 4);
%! assert_equal (size (datasample (dat, 3, 1)), [3 4]);

%!test
%! dat = randn (10, 4);
%! assert_equal (size (datasample (dat, 3, 2)), [10 3]);

%!test
%! ## Edge cases with empty arrays and k=0
%! assert_equal (datasample ([], 0), zeros (0, 0));
%! assert_equal (datasample (zeros (0, 3), 0), zeros (0, 3));

%!test
%! ## k = 0 with weights, sampling with replacement
%! assert_equal (datasample ([1 2 3], 0, 'Weights', [1 1 1]), zeros (1, 0));

%!test
%! ## k = 0 with weights, sampling without replacement
%! assert_equal (datasample ([1 2 3], 0, 'Replace', false, ...
%!                          'Weights', [1 1 1]), zeros (1, 0));

%!test
%! ## Inf weight with replacement always selects the Inf-weighted element
%! assert_equal (datasample ([1 2 3 4 5], 2, ...
%!                           'Weights', [Inf 1 1 1 1], ...
%!                           'Replace', true), [1 1]);
%!test
%! ## Several Inf weights with replacement draw among them alone
%! sampled = datasample (1:5, 20, 'Weights', [Inf 1 Inf 1 1]);
%! assert_equal (all (sampled == 1 | sampled == 3), true);
%!test
%! ## Inf weight without replacement selects the Inf-weighted element first
%! sampled = datasample ([1 2 3 4 5], 2, ...
%!                       'Weights', [Inf 1 1 1 1], ...
%!                       'Replace', false);
%! assert_equal (sampled(1), 1);
%!test
%! ## Several Inf weights without replacement are all drawn first
%! sampled = datasample (1:5, 3, 'Weights', [Inf 1 Inf 1 1], 'Replace', false);
%! assert_equal (sort (sampled(1:2)), [1 3]);
%!test
%! ## Integer weights with replacement draw as the same weights in double
%! rand ('twister', 5);
%! sampled = datasample (1:3, 50, 'Weights', uint8 ([100, 100, 200]));
%! rand ('twister', 5);
%! expected = datasample (1:3, 50, 'Weights', [100, 100, 200]);
%! assert_equal (sampled, expected);
%! assert_equal (unique (sampled), [1, 2, 3]);
%!test
%! ## Integer weights without replacement draw as the same weights in double
%! rand ('twister', 5);
%! sampled = datasample (1:9, 9, 'Weights', uint8 (1:9), 'Replace', false);
%! rand ('twister', 5);
%! expected = datasample (1:9, 9, 'Weights', 1:9, 'Replace', false);
%! assert_equal (sampled, expected);

