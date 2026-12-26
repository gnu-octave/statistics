## Copyright (C) 2001 Paul Kienzle <pkienzle@users.sf.net>
## Copyright (C) 2023-2026 Andreas Bertsatos <abertsatos@biol.uoa.gr>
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
## @deftypefn  {statistics} {@var{m} =} trimmean (@var{x}, @var{p})
## @deftypefnx {statistics} {@var{m} =} trimmean (@var{x}, @var{p}, @var{flag})
## @deftypefnx {statistics} {@var{m} =} trimmean (@dots{}, @qcode{'all'})
## @deftypefnx {statistics} {@var{m} =} trimmean (@dots{}, @var{dim})
## @deftypefnx {statistics} {@var{m} =} trimmean (@dots{}, @var{vecdim})
##
## Compute the trimmed mean.
##
## The trimmed mean of @var{x} is defined as the mean of @var{x} excluding the
## highest and lowest @math{k} data values of @var{x}, calculated as
## @qcode{@var{k} = n * (@var{p} / 100) / 2)}, where @var{n} is the sample size.
##
## @code{@var{m} = trimmean (@var{x}, @var{p})} returns the mean of @var{x}
## after removing the outliers in @var{x} defined by @var{p} percent.
## @itemize
## @item If @var{x} is a vector, then @code{trimmean (@var{x}, @var{p})} is the
## mean of all the values of @var{x}, computed after removing the outliers.
## @item If @var{x} is a matrix, then @code{trimmean (@var{x}, @var{p})} is a
## row vector of column means, computed after removing the outliers.
## @item If @var{x} is a multidimensional array, then @code{trimmean} operates
## along the first nonsingleton dimension of @var{x}.
## @end itemize
##
## To specify the operating dimension(s) when @var{x} is a matrix or a
## multidimensional array, use the @var{dim} or @var{vecdim} input argument.
##
## @code{trimmean} treats @qcode{NaN} values in @var{x} as missing values and
## removes them.  @var{x} must be of class double or single.
##
## @code{@var{m} = trimmean (@var{x}, @var{p}, @var{flag})} specifies how to
## trim when @math{k}, i.e. half the number of outliers, is not an integer.
## @var{flag} can be specified as one of the following values:
## @multitable @columnfractions 0.2 0.75
## @headitem Value @tab Description
## @item @qcode{'round'} @tab Round @math{k} to the nearest integer.  This
## is the default.
## @item @qcode{'floor'} @tab Round @math{k} down to the next smaller
## integer.
## @item @qcode{'weighted'} @tab If @math{k = i + f}, where @math{i} is an
## integer and @math{f} is a fraction, compute a weighted mean with weight
## @math{(1 - f)} for the @math{(i + 1)}-th and @math{(n - i)}-th values, and
## full weight for the values between them.
## @end multitable
##
## @code{@var{m} = trimmean (@dots{}, @qcode{'all'})} returns the trimmed mean
## of all the values in @var{x} using any of the input argument combinations in
## the previous syntaxes.
##
## @code{@var{m} = trimmean (@dots{}, @var{dim})} returns the trimmed mean along
## the operating dimension @var{dim} specified as a positive integer scalar.  If
## not specified, then the default value is the first nonsingleton dimension of
## @var{x}, i.e. whose size does not equal 1.  If @var{dim} is greater than
## @qcode{ndims (@var{X})} or if @qcode{size (@var{x}, @var{dim})} is 1, then
## @code{trimmean} returns @var{x}.
##
## @code{@var{m} = trimmean (@dots{}, @var{vecdim})} returns the trimmed mean
## over the dimensions specified in the vector @var{vecdim}.  For example, if
## @var{x} is a 2-by-3-by-4 array, then @code{mean (@var{x}, [1 2])} returns a
## 1-by-1-by-4 array.  Each element of the output array is the mean of the
## elements on the corresponding page of @var{x}.  If @var{vecdim} indexes all
## dimensions of @var{x}, then it is equivalent to @code{mean (@var{x}, "all")}.
## Any dimension in @var{vecdim} greater than @code{ndims (@var{x})} is ignored.
##
## @var{flag} and @qcode{'all'} can also be given as string scalars.
##
## @seealso{mean}
## @end deftypefn

function m = trimmean (x, p, varargin)

  if (nargin < 2 || nargin > 4)
    print_usage;
  endif

  if (! isfloat (x))
    error ("trimmean: X must contain double or single values.");
  endif

  ## A non-scalar percentage used to slip through, because each half of the
  ## range test was then itself non-scalar and neither branch was taken: the
  ## trimming ran on a colon built from a vector and returned an untrimmed
  ## mean behind a warning.
  if (! isscalar (p) || ! isreal (p) || p < 0 || p >= 100)
    error ("trimmean: PERCENT must be a real scalar in the range [0, 100).");
  endif

  ## Take a string scalar as a character vector
  for i = 1:numel (varargin)
    if (isstring (varargin{i}) && isscalar (varargin{i})
                               && ! ismissing (varargin{i}))
      varargin{i} = char (varargin{i});
    endif
  endfor

  ## Parse extra arguments
  if (nargin < 3)
    flag = [];
    dim = [];
  elseif (nargin < 4)
    if (ischar (varargin{1}) && ! strcmpi (varargin{1}, 'all'))
      flag = varargin{1};
      dim = [];
    else
      flag = [];
      dim = varargin{1};
    endif
  else
    flag = varargin{1};
    dim = varargin{2};
  endif

  ## Get size of X
  szx = size (x);
  ndx = ndims (x);

  ## Check FLAG
  if ((isnumeric (flag) || ischar (flag)) && isempty (flag))
    flag = 'round';
  endif
  if (! (ischar (flag) && isrow (flag) &&
         any (strcmpi (flag, {'round', 'floor', 'weighted'}))))
    error ("trimmean: invalid FLAG argument.");
  endif

  ## Handle special case X = [] when DIM is not specified
  if (isnumeric (dim) && isempty (dim) && isequal (szx, [0, 0]))
    m = NaN (class (x));
    return
  endif

  ## Check DIM
  if (isnumeric (dim) && isempty (dim))
    (dim = find (szx != 1, 1)) || (dim = 1);
  endif
  if (ischar (dim) && strcmpi (dim, 'all'))
    x = x(:);
    dim = 1;
    szx = size (x);
    ndx = 2;
  endif
  if (! (isnumeric (dim) && isreal (dim) && isvector (dim) &&
         all (isfinite (dim)) && all (dim > 0) && all (fix (dim) == dim)))
    error ("trimmean: DIM must be a positive integer scalar or vector.");
  endif
  vecdim_flag = false;
  if (numel (dim) > 1)
    dim = sort (dim);
    if (! all (diff (dim)))
      error ("trimmean: VECDIM must contain non-repeating positive integers.");
    endif
    vecdim_flag = true;
  endif

  ## If DIM is a scalar greater than ndims, return X
  if (isscalar (dim) && dim > ndx)
    m = x;
    return
  endif

  ## If DIM is a scalar and size (x, dim) == 1, return X
  if (isscalar (dim) && size (x, dim) == 1)
    m = x;
    return
  endif

  ## If DIM is a vector, ignore any value > ndims (x)
  if (numel (dim) > 1)
    dim(dim > ndx) = [];
    if (isempty (dim))
      m = x;
      return
    endif
  endif

  ## Permute dim to simplify all operations along dim1.  At func. end ipermute.
  if (numel (dim) > 1 || dim != 1)
    perm = 1:ndx;
    if (! vecdim_flag)
      ## Move dim to dim 1
      perm([1, dim]) = [dim, 1];
      x = permute (x, perm);
      szx([1, dim]) = szx([dim, 1]);
      dim = 1;
    else
      ## Move vecdims to front
      perm(dim) = [];
      perm = [dim, perm];
      x = permute (x, perm);
      ## Reshape all vecdims into dim1
      num_dim = prod (szx(dim));
      szx(dim) = [];
      szx = [num_dim, ones(1, numel(dim)-1), szx];
      x = reshape (x, szx);
      dim = 1;
    endif
    perm_flag = true;
  else
    perm_flag = false;
  endif

  ## Create output matrix
  sizem = size (x);
  sizem(dim) = 1;

  ## Sort X along 1st dimensions
  x = sort (x, 1);

  ## No missing data, all columns have the same length
  if (! any (isnan (x(:))))
    if (isempty (x))
        n = 0;
    else
        n = size (x, 1);
    endif
    m = trim (x, n, p, flag, sizem);
    m = reshape (m, sizem);
  ## With missing data, each column is computed separately
  else
    m = NaN (sizem, class (x));
    for j = 1:prod (sizem(2:end))
      n = find (! isnan (x(:,j)), 1, 'last');
      m(j) = trim (x(:,j), n, p, flag, [1, 1]);
    endfor
  endif

  ## Inverse permute back to correct dimensions (if necessary)
  if (perm_flag)
    m = ipermute (m, perm);
  endif

endfunction

## Help function for handling different flags
function m = trim (x, n, p, flag, sizem)
  switch (lower (flag))
    case 'round'
      k = n * p / 200;
      k0 = round (k - eps (k));
      if (! isempty (n) && n > 0 && k0 < n / 2)
        m = mean (x((k0+1):(n-k0),:), 1);
      else
        m = NaN (sizem, class (x));
      endif
    case 'floor'
      k0 = floor (n * p / 200);
      if (! isempty (n) && n > 0 && k0 < n / 2)
        m = mean (x((k0+1):(n-k0),:), 1);
      else
        m = NaN (sizem, class (x));
      endif
    case 'weighted'
      k = n * p / 200;
      k0 = floor (k);
      fr = 1 + k0 - k;
      if (! isempty (n) && n > 0 && (k0 < n / 2 || fr > 0))
        m = (sum (x((k0+2):(n-k0-1),:),1) + fr * x(k0+1,:) + fr * x(n-k0,:)) ...
             / (max (0, n - 2 * k0 - 2) + 2 * fr);
      else
        m = NaN (sizem, class (x));
      endif
  endswitch
endfunction

## Test output
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! assert_equal (trimmean (x, 10, 'all'), 19.4722, 1e-4);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! out = trimmean (x, 10, [1, 2]);
%! assert_equal (out(1,1,1), 10.3889, 1e-4);
%! assert_equal (out(1,1,2), 29.6111, 1e-4);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! x([4, 38]) = NaN;
%! assert_equal (trimmean (x, 10, 'all'), 19.3824, 1e-4);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! out = trimmean (x, 10, 1);
%! assert_equal (out(:,:,1), [-17.6, 8, 13, 18]);
%! assert_equal (out(:,:,2), [23, 28, 33, 10.6]);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! x([4, 38]) = NaN;
%! out = trimmean (x, 10, 1);
%! assert_equal (out(:,:,1), [-23, 8, 13, 18]);
%! assert_equal (out(:,:,2), [23, 28, 33, 3.75]);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! out = trimmean (x, 10, 2);
%! assert_equal (out(:,:,1), [8.5; 9.5; -15.25; 11.5; 12.5]);
%! assert_equal (out(:,:,2), [28.5; -4.75; 30.5; 31.5; 32.5]);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! x([4, 38]) = NaN;
%! out = trimmean (x, 10, 2);
%! assert_equal (out(:,:,1), [8.5; 9.5; -15.25; 14; 12.5]);
%! assert_equal (out(:,:,2), [28.5; -4.75; 28; 31.5; 32.5]);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! out = trimmean (x, 10, [1, 2, 3]);
%! assert_equal (out, trimmean (x, 10, 'all'));

## Test N-D array with NaNs
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! x([4, 38]) = NaN;
%! out = trimmean (x, 10, [1, 2]);
%! assert_equal (out(1,1,1), 10.7647, 1e-4);
%! assert_equal (out(1,1,2), 29.1176, 1e-4);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! x([4, 38]) = NaN;
%! out = trimmean (x, 10, [1, 3]);
%! assert_equal (out, [2.5556, 18, 23, 11.6667], 1e-4);
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! x([4, 38]) = NaN;
%! out = trimmean (x, 10, [2, 3]);
%! assert_equal (out, [18.5; 2.3750; 3.2857; 24; 22.5], 1e-4);

%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! x([4, 38]) = NaN;
%! out = trimmean (x, 10, [1, 2, 3]);
%! assert_equal (out, trimmean (x, 10, 'all'));
%!test
%! x = reshape (1:40, [5, 4, 2]);
%! x([3, 37]) = -100;
%! x([4, 38]) = NaN;
%! out = trimmean (x, 10, [2, 3, 5]);
%! assert_equal (out, [18.5; 2.3750; 3.2857; 24; 22.5], 1e-4);

## Test bug reported in PR #381
%!assert_equal (trimmean ([1, 2, 3, 4, 5], 40), 3)

## Test special cases
%!assert_equal (trimmean (reshape (1:40, [5, 4, 2]), 10, 4), reshape (1:40, [5, 4, 2]))
%!assert_equal (trimmean ([], 10), NaN)
%!assert_equal (trimmean ([1;2;3;4;5], 10, 2), [1;2;3;4;5])
%!assert_equal (trimmean ([1, 2, 3; 4, 5, 6], 10, [3, 4]), [1, 2, 3; 4, 5, 6])

%!test
%! ## Row vector with explicit dimension 1
%! assert_equal (trimmean ([1, 2, 3], 10, 1), [1, 2, 3]);

%!test
%! ## Row vector with explicit dimension 2 
%! assert_equal (trimmean ([1, 2, 3], 10, 2), 2);

%!test
%! ## Empty array with non-operating dimension preserved (dim=1)
%! assert_equal (trimmean (zeros (0, 5), 10, 1), NaN (1, 5));

%!test
%! ## Empty array with non-operating dimension preserved (dim=2)
%! assert_equal (trimmean (zeros (2, 0), 10, 2), NaN (2, 1));

## Test empty X with explicit DIM
%!assert_equal (trimmean ([], 10, 1), zeros (1, 0))
%!assert_equal (trimmean ([], 10, 2), zeros (0, 1))
%!assert_equal (trimmean ([], 10, 'all'), NaN)
%!assert_equal (trimmean ([], 10, 'weighted', 2), zeros (0, 1))
%!assert_equal (trimmean (single ([]), 10, 1), zeros (1, 0, 'single'))

## Test empty FLAG and DIM arguments
%!assert_equal (trimmean ([1 2 3 4], 10, ''), 2.5)
%!assert_equal (trimmean ([1 2 3 4], 10, '', 2), 2.5)
%!assert_equal (trimmean ([1 2 3 4], 10, [], 2), 2.5)
%!assert_equal (trimmean ([1 2 3 4], 10, []), 2.5)
%!assert_equal (trimmean ([1 2 3 4], 10, 'weighted', []), 2.5)
%!assert_equal (trimmean ([], 10, ''), NaN)

## Test single X
%!assert_equal (trimmean (single ([1 2; 3 4]), 10, 3), single ([1 2; 3 4]))
%!test  # FLAG and 'all' as string scalars
%! x = [1, 2, 3; 4, 5, 100];
%! assert_equal (trimmean (x, 30, string ('all')), 3.5);
%! assert_equal (trimmean (x(:), 30, string ('floor')), 115 / 6, 1e-14);
%! assert_equal (trimmean (x, 30, string ('weighted'), string ('all')), ...
%!               5.7380952380952372, 1e-14);

## Test input validation
%!error<Invalid call to trimmean.  Correct usage is:> trimmean (1)
%!error<Invalid call to trimmean.  Correct usage is:> trimmean (1,2,3,4,5)
%!error<trimmean: X must contain double or single values.> ...
%! trimmean (int8 ([1 2 3 4]), 10)
%!error<trimmean: X must contain double or single values.> ...
%! trimmean (int8 ([]), 10)
%!error<trimmean: X must contain double or single values.> ...
%! trimmean ([true false], 10)
%!error<trimmean: X must contain double or single values.> ...
%! trimmean (logical ([]), 10, 1)
%!error<trimmean: X must contain double or single values.> ...
%! trimmean ('abd', 10)
%!error<trimmean: PERCENT must be a real scalar in the range \[0, 100\).> ...
%! trimmean ([1 2 3 4], -10)
%!error<trimmean: PERCENT must be a real scalar in the range \[0, 100\).> ...
%! trimmean ([1 2 3 4], 100)
%!error<trimmean: PERCENT must be a real scalar in the range \[0, 100\).> ...
%! trimmean ([1 2 3 4], [10, 20])
%!error<trimmean: PERCENT must be a real scalar in the range \[0, 100\).> ...
%! trimmean ([1 2 3 4], [])
%!error<trimmean: PERCENT must be a real scalar in the range \[0, 100\).> ...
%! trimmean ([1 2 3 4], 10 + 2i)
%!error<trimmean: invalid FLAG argument.> trimmean ([1 2 3 4], 10, 'flag')
%!error<trimmean: invalid FLAG argument.> trimmean ([1 2 3 4], 10, 'flag', 1)
%!error<trimmean: invalid FLAG argument.> trimmean ([], 10, 'flag')
%!error<trimmean: invalid FLAG argument.> ...
%! trimmean ([1; 2; 3; 4], 10, {'weighted'}, 1)
%!error<trimmean: invalid FLAG argument.> trimmean ([1 2 3 4], 10, {}, 1)
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, -1)
%!error<trimmean: invalid FLAG argument.> ...
%! trimmean ([1 2 3 4], 10, string (missing), 1)
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, string ({'all', 'all'}))
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, 'floor', -1)
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean (reshape (1:40, [5, 4, 2]), 10, [-1, 2])
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, true)
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, 'weighted', true)
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, {1})
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, {})
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, 'weighted', {})
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, 'weighted', '')
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, 'weighted', 'foo')
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, 'weighted', {1})
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, 1i)
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([1 2 3 4], 10, [1, 1i])
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([], 10, true)
%!error<trimmean: DIM must be a positive integer scalar or vector.> ...
%! trimmean ([], 10, {})
%!error<trimmean: VECDIM must contain non-repeating positive integers.> ...
%! trimmean (reshape (1:40, [5, 4, 2]), 10, [1, 2, 2])
