## Copyright (C) 2023-2024 Andreas Bertsatos <abertsatos@biol.uoa.gr>
## Copyright (C) 2023 Mohammed Azmat Khan <azmat.dev0@gmail.com>
## Copyright (C) 2025 Swayam Shah <swayamshah66@gmail.com>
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
## @deftypefn  {statistics} {@var{idx} =} knnsearch (@var{X}, @var{Y})
## @deftypefnx {statistics} {[@var{idx}, @var{D}] =} knnsearch (@var{X}, @var{Y})
## @deftypefnx {statistics} {[@dots{}] =} knnsearch (@dots{}, @var{name}, @var{value})
##
## Find k-nearest neighbors from input data.
##
## @code{@var{idx} = knnsearch (@var{X}, @var{Y})} finds @math{K} nearest
## neighbors in @var{X} for @var{Y}. It returns @var{idx} which contains indices
## of @math{K} nearest neighbors of each row of @var{Y}, If not specified,
## @qcode{@var{K} = 1}.  @var{X} must be an @math{N*P} numeric matrix of input
## data, where rows correspond to observations and columns correspond to
## features or variables.  @var{Y} is an @math{M*P} numeric matrix with query
## points, which must have the same numbers of column as @var{X}.
##
## @code{[@var{idx}, @var{D}] = knnsearch (@var{X}, @var{Y})} also returns the
## the distances, @var{D}, which correspond to the @math{K} nearest neighbour in
## @var{X} for each @var{Y}
##
## Additional parameters can be specified by @qcode{Name-Value} pair arguments.
##
## @multitable @columnfractions 0.18 0.8
## @headitem @var{Name} @tab @var{Value}
##
## @item @qcode{'K'} @tab is the number of nearest neighbors to be found
## in the kNN search.  It must be a positive integer value and by default it is
## 1.
##
## @item @qcode{'P'} @tab is the Minkowski distance exponent and it must be
## a positive scalar.  This argument is only valid when the selected distance
## metric is @qcode{'minkowski'}.  By default it is 2.  An exponent of
## @code{Inf} gives the Chebychev distance.
##
## @item @qcode{'Scale'} @tab is the scale parameter for the standardized
## Euclidean distance and it must be a nonnegative numeric vector of equal
## length to the number of columns in @var{X}.  This argument is only valid when
## the selected distance metric is @qcode{'seuclidean'}, in which case each
## coordinate of @var{X} is scaled by the corresponding element of
## @qcode{'scale'}, as is each query point in @var{Y}.  By default, the scale
## parameter is the standard deviation of each coordinate in @var{X}.
##
## @item @qcode{'Cov'} @tab is the covariance matrix for computing the
## mahalanobis distance and it must be a positive definite matrix matching the
## the number of columns in @var{X}.  This argument is only valid when the
## selected distance metric is @qcode{'mahalanobis'}.
##
## @item @qcode{'BucketSize'} @tab is the maximum number of data points in
## the leaf node of the Kd-tree and it must be a positive integer.  This
## argument is only valid when the selected search method is @qcode{'kdtree'}.
##
## @item @qcode{'SortIndices'} @tab is a boolean flag to sort the returned
## indices in ascending order by distance and it is @qcode{true} by default.
## When the selected search method is @qcode{'exhaustive'} or the
## @qcode{'IncludeTies'} flag is true, @code{knnsearch} always sorts the
## returned indices.
##
## @item @qcode{'Distance'} @tab is the distance metric used by
## @code{knnsearch} as specified below:
## @end multitable
##
## @multitable @columnfractions 0.2 0.75
## @item @qcode{'euclidean'} @tab Euclidean distance.
## @item @qcode{'seuclidean'} @tab standardized Euclidean distance.  Each
## coordinate difference between the rows in @var{X} and the query matrix
## @var{Y} is scaled by dividing by the corresponding element of the standard
## deviation computed from @var{X}.  To specify a different scaling, use the
## @qcode{'Scale'} name-value argument.
## @item @qcode{'cityblock'} @tab City block distance.
## @item @qcode{'chebychev'} @tab Chebychev distance (maximum coordinate
## difference).  A difference of @code{Inf - Inf} is @code{NaN}, and so is the
## distance, as for every other metric; MATLAB passes over it.
## @item @qcode{'minkowski'} @tab Minkowski distance.  The default exponent
## is 2.  To specify a different exponent, use the @qcode{'P'} name-value
## argument.
## @item @qcode{'mahalanobis'} @tab Mahalanobis distance, computed using a
## positive definite covariance matrix.  To change the value of the covariance
## matrix, use the @qcode{'Cov'} name-value argument.
## @item @qcode{'cosine'} @tab Cosine distance.
## @item @qcode{'correlation'} @tab One minus the sample linear correlation
## between observations (treated as sequences of values).
## @item @qcode{'spearman'} @tab One minus the sample Spearman's rank
## correlation between observations (treated as sequences of values).
## @item @qcode{'hamming'} @tab Hamming distance, which is the percentage
## of coordinates that differ.
## @item @qcode{'jaccard'} @tab One minus the Jaccard coefficient, which is
## the percentage of nonzero coordinates that differ.
## @item @var{@@distfun} @tab Custom distance function handle.  A distance
## function of the form @code{function @var{D2} = distfun (@var{XI}, @var{YI})},
## where @var{XI} is a @math{1*P} vector containing a single observation in
## @math{P}-dimensional space, @var{YI} is an @math{N*P} matrix containing an
## arbitrary number of observations in the same @math{P}-dimensional space, and
## @var{D2} is an @math{N*P} vector of distances, where @qcode{(@var{D2}k)} is
## the distance between observations @var{XI} and @qcode{(@var{YI}k,:)}.
## @end multitable
##
## @multitable @columnfractions 0.18 0.8
## @item @qcode{'NSMethod'} @tab is the nearest neighbor search method used
## by @code{knnsearch} as specified below.
## @end multitable
##
## @multitable @columnfractions 0.2 0.75
## @item @qcode{'kdtree'} @tab Creates and uses a Kd-tree to find nearest
## neighbors.  @qcode{'kdtree'} is the default value when the number of columns
## in @var{X} is less than or equal to 10, @var{X} is not sparse, and the
## distance metric is @qcode{'euclidean'}, @qcode{'cityblock'},
## @qcode{'manhattan'}, @qcode{'chebychev'}, or @qcode{'minkowski'}.  Otherwise,
## the default value is @qcode{'exhaustive'}.  This argument is only valid when
## the distance metric is one of the four aforementioned metrics.
## @item @qcode{'exhaustive'} @tab Uses the exhaustive search algorithm by
## computing the distance values from all the points in @var{X} to each point in
## @var{Y}.
## @end multitable
##
## @multitable @columnfractions 0.18 0.8
## @item @qcode{'IncludeTies'} @tab is a boolean flag to indicate if the
## returned values should contain the indices that have same distance as the
## @math{K^th} neighbor.  When @qcode{false}, @code{knnsearch} chooses the
## observation with the smallest index among the observations that have the same
## distance from a query point.  When @qcode{true}, @code{knnsearch} includes
## all nearest neighbors whose distances are equal to the @math{K^th} smallest
## distance in the output arguments.  To specify @math{K}, use the @qcode{'K'}
## name-value pair argument.  In that case @var{idx} and @var{D} are
## @math{M}-by-@math{1} cell arrays and each cell holds a @emph{row} vector,
## whichever search method is used.
## @end multitable
##
## @seealso{rangesearch, pdist2, fitcknn}
## @end deftypefn

function [idx, dist] = knnsearch (X, Y, varargin)

  ## Check input data
  if (nargin < 2)
    error ("knnsearch: too few input arguments.");
  endif

  if (size (X, 2) != size (Y, 2))
    error ("knnsearch: number of columns in X and Y must match.");
  endif

  ## Add default values
  K = 1;                    # Number of nearest neighbors
  P = 2;                    # Exponent for Minkowski distance
  S = [];                   # Scale for the standardized Euclidean distance
  C = [];                   # Covariance matrix for Mahalanobis distance
  BS = 50;                  # Maximum number of points per leaf node for Kd-tree
  SI = true;                # Sort returned indices according to distance
  Distance = 'euclidean';   # Distance metric to be used
  NSMethod = [];            # Nearest neighbor search method
  InclTies = false;         # Include ties for distance with kth neighbor
  DistParameter = [];       # Distance parameter for pdist2

  ## Parse additional parameters in Name/Value pairs
  PSC = 0;
  PG = false;
  while (numel (varargin) > 0)
    switch (tolower (varargin{1}))
      case 'k'
        K = varargin{2};
      case 'p'
        P = varargin{2};
        PSC += 1;
        PG = true;
      case 'scale'
        S = varargin{2};
        PSC += 1;
      case 'cov'
        C = varargin{2};
        PSC += 1;
      case 'bucketsize'
        BS = varargin{2};
      case 'sortindices'
        SI = varargin{2};
      case 'distance'
        Distance = varargin{2};
        ## 'manhattan' is this package's documented alias of 'cityblock' and
        ## is resolved here, so every search path takes it.  MATLAB has no
        ## such name and refuses it.
        if (ischar (Distance) && strcmpi (Distance, 'manhattan'))
          Distance = 'cityblock';
        endif
      case 'nsmethod'
        NSMethod = varargin{2};
      case 'includeties'
        InclTies = varargin{2};
      otherwise
        error ("knnsearch: invalid NAME in optional pairs of arguments.");
    endswitch
    varargin(1:2) = [];
  endwhile

  ## Check input parameters
  if (PSC > 1)
    error ("knnsearch: only a single distance parameter can be defined.");
  endif
  if (! isscalar (K) || ! isnumeric (K) || K < 1 || K != round (K))
    error ("knnsearch: invalid value of K.");
  endif
  K = min (K, rows (X));
  if (! (isscalar (P) && isnumeric (P) && P > 0))
    error ("knnsearch: invalid value of Minkowski Exponent.");
  endif
  if (PG && ! (ischar (Distance) && strcmpi (Distance, 'minkowski')))
    error ("knnsearch: 'P' applies only to the minkowski metric.");
  endif
  if (! isempty (S))
    if (any (S) < 0 || numel (S) != columns (X)
                    || ! strcmpi (Distance, 'seuclidean'))
      error ("knnsearch: invalid value in Scale or the size of Scale.");
    endif
  endif
  if (! isempty (C))
    if (! strcmpi (Distance, 'mahalanobis') || ! ismatrix (C)
                                            || ! isnumeric (C))
      error (strcat ("knnsearch: invalid value in Cov, Cov can only", ...
                     " be given for mahalanobis distance."));
    endif
  endif
  if (! isscalar (BS) || ! isnumeric (BS) || BS < 0 || fix (BS) != BS)
    error ("knnsearch: invalid value of bucketsize.");
  endif

  ## Select the appropriate distance parameter
  if (strcmpi (Distance, 'minkowski'))
    DistParameter = P;
    ## A Minkowski exponent of Inf is the Chebychev distance, its limit, which
    ## every search below computes directly
    if (P == Inf)
      Distance = 'chebychev';
      DistParameter = [];
    endif
  elseif (strcmpi (Distance, 'seuclidean'))
    DistParameter = S;
  elseif (strcmpi (Distance, 'mahalanobis'))
    DistParameter = C;
  endif

  ## Check NSMethod and set kdtree as default if the conditions match
  if (isempty (NSMethod))
    ## Set default method 'kdtree' if conditions are satisfied;
    if (! issparse (X) && (columns (X) <= 10) &&
       (strcmpi (Distance, 'euclidean') || strcmpi (Distance, 'cityblock')
     || strcmpi (Distance, 'manhattan') || strcmpi (Distance, 'minkowski')
     || strcmpi (Distance, 'chebychev')))
      NSMethod = 'kdtree';
    else
      NSMethod = 'exhaustive';
    endif
  else
    ## Disallow kdtree with custom distance functions
    if (strcmpi (NSMethod, 'kdtree') && isa (Distance, 'function_handle'))
      error (strcat ("knnsearch: 'kdtree' cannot be used", ...
                     " with custom distance functions."));
    endif
    ## Check if kdtree can be used
    if (strcmpi (NSMethod, 'kdtree') && ! (strcmpi (Distance, 'euclidean')
     || strcmpi (Distance, 'cityblock') || strcmpi (Distance, 'minkowski')
     || strcmpi (Distance, 'chebychev')))
      error (strcat ("knnsearch: 'kdtree' cannot be used", ...
                     " with the given distance metric."));
    endif
  endif

  ## Distances are computed in single precision when either the training data
  ## or the query is single, and in double otherwise.  The indices are always
  ## double.
  cls = "double";
  if (isa (X, "single") || isa (Y, "single"))
    cls = "single";
  endif
  X = cast (X, cls);
  Y = cast (Y, cls);

  ## With no observations to search, or no query points to search for, there
  ## is nothing to compute.  K is already capped at ROWS (X), so ROWS (Y) by K
  ## gives the shapes MATLAB returns in both cases and in the case where both
  ## are empty.  This returns before the search, which cannot take an empty
  ## argument: the Kd-tree indexes its first point and the compiled exhaustive
  ## search refuses one outright.
  if (rows (X) == 0 || rows (Y) == 0)
    if (InclTies)
      idx = repmat ({zeros(1, 0)}, rows (Y), 1);
      dist = repmat ({zeros(1, 0, cls)}, rows (Y), 1);
    else
      idx = zeros (rows (Y), K);
      dist = zeros (rows (Y), K, cls);
    endif
    return;
  endif

  ## Check for NSMethod
  if (strcmpi (NSMethod, 'kdtree'))
    ## Build kdtree and search the query point
    kdtree = __build_kdtree__ (1:size (X,1), 0, X, BS);

    ## Check for ties and sortindices
    if (! InclTies)
      ## Only return k neighbors
      dist = zeros (rows (Y), K, cls);
      idx = zeros (rows (Y), K);
      for i = 1:rows (Y)
        [temp_idx, temp_D] = __search_kdtree__ (kdtree, Y(i,:), K, X, ...
                                                Distance, DistParameter, ...
                                                false);
        if (SI)
          [sorted_D, sort_idx] = sort (temp_D);
          idx(i,:) = temp_idx(sort_idx);
          dist(i,:) = sorted_D;
        else
          idx(i,:) = temp_idx;
          dist(i,:) = temp_D;
        endif
      endfor
    else
      ## Return all neighbors as cell
      dist = cell (rows (Y), 1);
      idx = cell (rows (Y), 1);
      for i = 1:rows (Y)
        [temp_idx, temp_D] = __search_kdtree__ (kdtree, Y(i,:), K, ...
                                                X, Distance, DistParameter, ...
                                                false);
        if (isnan (temp_D(end)))
          ## A NaN distance ties nothing, so the K found are the answer, laid
          ## in row order as the range search below returns them
          [tied_idx, o] = sort (temp_idx);
          tied_D = temp_D(o);
        else
          r = temp_D(end) + 1e-10; # Add small epsilon to capture ties
          [tied_idx, tied_D] = __search_kdtree__ (kdtree, Y(i,:), Inf, X, ...
                                                  Distance, DistParameter, ...
                                                  true, r);
        endif
        ## Each cell holds a row vector, as MATLAB returns and as both the
        ## exhaustive path below and RANGESEARCH already did.  The kd-tree
        ## search returns columns, so they are laid down explicitly here.
        if (SI)
          [sorted_D, sort_idx] = sort (tied_D);
          idx{i}  = tied_idx(sort_idx)(:).';
          dist{i} = sorted_D(:).';
        else
          idx{i}  = tied_idx(:).';
          dist{i} = tied_D(:).';
        endif
      endfor
    endif
  else

    ## Where the metric is one the compiled search knows, the whole search
    ## runs there: each distance is compared against a running list of the K
    ## best and discarded, so the M-by-N matrix is never formed.  That matrix
    ## is what puts a ceiling on N, being 128 MB at four thousand points
    ## against four thousand, and forming it cost about half of this branch.
    ## Every other metric keeps the older route, pdist2 followed by a partial
    ## selection.
    if (! InclTies && ischar (Distance)
        && any (strcmpi (Distance, {'euclidean', 'cityblock', ...
                                    'chebychev', 'minkowski'})))
      [idx, dist] = __knnbrute__ (X, Y, K, lower (Distance), DistParameter);

    ## Calculate all distances.  The single-neighbour shortcut applies only
    ## when ties are not wanted: taking the minimum returns one neighbour
    ## whatever else sits at the same distance, so asking for K = 1 with
    ## 'IncludeTies' used to get the flag silently ignored, and a double where
    ## a cell was promised.
    elseif (K == 1 && ! InclTies)
      D = pdist2 (X, Y, Distance, DistParameter);
      D = reshape (D', size (Y, 1), size (X, 1));
      [dist, idx] = min (D, [], 2);
    else            # always sort indices in this case
      if (InclTies)
        dist = cell (rows (Y), 1);
        idx = cell (rows (Y), 1);
        for i = 1:rows (Y)
          D = pdist2 (X, Y(i,:), Distance, DistParameter);
          [dt, id] = sort (D);
          kth_dist = dt(K);
          tied_idx = (dt <= kth_dist);
          ## A NaN distance ties nothing, so the K nearest are the answer
          if (isnan (kth_dist))
            tied_idx = ((1:numel (dt))' <= K);
          endif
          dist {i} = dt(tied_idx, :)';
          idx {i} = id(tied_idx, :)';
        endfor
      else
        ## No ties included.  The K smallest come from a partial selection
        ## rather than from sorting every row and discarding the tail, which
        ## is where this branch used to spend most of its time.
        D = pdist2 (X, Y, Distance, DistParameter);
        D = reshape (D', size (Y, 1), size (X, 1));
        [idx, dist] = __knnselect__ (D, K);
      endif
    endif
  endif

endfunction



%!demo
%! ## find 10 nearest neighbour of a point using different distance metrics
%! ## and compare the results by plotting
%! load fisheriris
%! X = meas(:,3:4);
%! Y = species;
%! point = [5, 1.45];
%!
%! ## calculate 10 nearest-neighbours by minkowski distance
%! [id, d] = knnsearch (X, point, 'K', 10);
%!
%! ## calculate 10 nearest-neighbours by minkowski distance
%! [idm, dm] = knnsearch (X, point, 'K', 10, 'distance', 'minkowski', 'p', 5);
%!
%! ## calculate 10 nearest-neighbours by chebychev distance
%! [idc, dc] = knnsearch (X, point, 'K', 10, 'distance', 'chebychev');
%!
%! ## plotting the results
%! gscatter (X(:,1), X(:,2), species, [.75 .75 0; 0 .75 .75; .75 0 .75], '.', 20);
%! title ('Fisher''s Iris Data - Nearest Neighbors with different types of distance metrics');
%! xlabel ('Petal length (cm)');
%! ylabel ('Petal width (cm)');
%!
%! line (point(1), point(2), 'marker', 'X', 'color', 'k', ...
%!       'linewidth', 2, 'displayname', 'query point')
%! line (X(id,1), X(id,2), 'color', [0.5 0.5 0.5], 'marker', 'o', ...
%!       'linestyle', 'none', 'markersize', 10, 'displayname', 'euclidean')
%! line (X(idm,1), X(idm,2), 'color', [0.5 0.5 0.5], 'marker', 'd', ...
%!       'linestyle', 'none', 'markersize', 10, 'displayname', 'Minkowski')
%! line (X(idc,1), X(idc,2), 'color', [0.5 0.5 0.5], 'marker', 'p', ...
%!       'linestyle', 'none', 'markersize', 10, 'displayname', 'chebychev')
%! xlim ([4.5 5.5]);
%! ylim ([1 2]);
%! axis square;

%!demo
%! ## knnsearch on iris dataset using kdtree method
%! load fisheriris
%! X = meas(:,3:4);
%! gscatter (X(:,1), X(:,2), species, [.75 .75 0; 0 .75 .75; .75 0 .75], '.', 20);
%! title ('Fisher''s iris dataset : Nearest Neighbors with kdtree search');
%!
%! ## new point to be predicted
%! point = [5 1.45];
%!
%! line (point(1), point(2), 'marker', 'X', 'color', 'k', ...
%!       'linewidth', 2, 'displayname', 'query point')
%!
%! ## knnsearch using kdtree method
%! [idx, d] = knnsearch (X, point, 'K', 10, 'NSMethod', 'kdtree');
%!
%! ## plotting predicted neighbours
%! line (X(idx,1), X(idx,2), 'color', [0.5 0.5 0.5], 'marker', 'o', ...
%!       'linestyle', 'none', 'markersize', 10, ...
%!       'displayname', 'nearest neighbour')
%! xlim ([4 6])
%! ylim ([1 3])
%! axis square
%! ## details of predicted labels
%! tabulate (species(idx))
%!
%! ctr = point - d(end);
%! diameter = 2 * d(end);
%! ##  Draw a circle around the 10 nearest neighbors.
%! h = rectangle ('position', [ctr, diameter, diameter], 'curvature', [1 1]);
%!
%! ## here only 8 neighbours are plotted instead of 10 since the dataset
%! ## contains duplicate values


## Test output
%!shared X, Y
%! X = [1, 2, 3, 4; 2, 3, 4, 5; 3, 4, 5, 6];
%! Y = [1, 2, 2, 3; 2, 3, 3, 4];
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'euclidean');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, ones (2, 1) * sqrt (2));
%!test
%! eucldist = @(v,m) sqrt (sumsq (repmat (v,rows (m),1)-m,2));
%! [idx, D] = knnsearch (X, Y, 'Distance', eucldist);
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, ones (2, 1) * sqrt (2));
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'euclidean', 'includeties', true);
%! assert_equal (iscell (idx), true);
%! assert_equal (iscell (D), true)
%! assert_equal (idx {1}, [1]);
%! assert_equal (idx {2}, [1, 2]);
%! assert_equal (D{1}, ones (1, 1) * sqrt (2));
%! assert_equal (D{2}, ones (1, 2) * sqrt (2));
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'euclidean', 'k', 2);
%! assert_equal (idx, [1, 2; 1, 2]);
%! assert_equal (D, [sqrt(2), 3.162277660168380; sqrt(2), sqrt(2)], 1e-14);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'seuclidean');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, ones (2, 1) * sqrt (2));
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'seuclidean', 'k', 2);
%! assert_equal (idx, [1, 2; 1, 2]);
%! assert_equal (D, [sqrt(2), 3.162277660168380; sqrt(2), sqrt(2)], 1e-14);
%!test
%! xx = [1, 2; 1, 3; 2, 4; 3, 6];
%! yy = [2, 4; 2, 6];
%! [idx, D] = knnsearch (xx, yy, 'Distance', 'mahalanobis');
%! assert_equal (idx, [3; 2]);
%! assert_equal (D, [0; 3.162277660168377], 1e-14);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'minkowski');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, ones (2, 1) * sqrt (2));
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'minkowski', 'p', 3);
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, ones (2, 1) * 1.259921049894873, 1e-14);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'cityblock');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, [2; 2]);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'chebychev');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, [1; 1]);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'cosine');
%! assert_equal (idx, [2; 3]);
%! assert_equal (D, [0.005674536395645; 0.002911214328620], 1e-14);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'correlation');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, ones (2, 1) * 0.051316701949486, 1e-14);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'spearman');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, ones (2, 1) * 0.051316701949486, 1e-14);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'hamming');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, [0.5; 0.5]);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'jaccard');
%! assert_equal (idx, [1; 1]);
%! assert_equal (D, [0.5; 0.5]);
%!test
%! [idx, D] = knnsearch (X, Y, 'Distance', 'jaccard', 'k', 2);
%! assert_equal (idx, [1, 2; 1, 2]);
%! assert_equal (D, [0.5, 1; 0.5, 0.5]);
%!test
%! a = [1, 5; 1, 2; 2, 2; 1.5, 1.5; 5, 1; 2 -1.34; 1, -3; 4, -4; -3, 1; 8, 9];
%! b = [1, 1];
%! [idx, D] = knnsearch (a, b, 'K', 5, 'NSMethod', 'kdtree', 'includeties', true);
%! assert_equal (iscell (idx), true);
%! assert_equal (iscell (D), true)
%! assert_equal (cell2mat (idx), [4, 2, 3, 6, 1, 5, 7, 9]);
%! assert_equal (cell2mat (D), [0.7071, 1.0000, 1.4142, 2.5447, 4.0000, 4.0000, 4.0000, 4.0000], 1e-4);
%!test
%! a = [1, 5; 1, 2; 2, 2; 1.5, 1.5; 5, 1; 2 -1.34; 1, -3; 4, -4; -3, 1; 8, 9];
%! b = [1, 1];
%! [idx, D] = knnsearch (a, b, 'K', 5, 'NSMethod', 'exhaustive', 'includeties', true);
%! assert_equal (iscell (idx), true);
%! assert_equal (iscell (D), true)
%! assert_equal (cell2mat (idx), [4, 2, 3, 6, 1, 5, 7, 9]);
%! assert_equal (cell2mat (D), [0.7071, 1.0000, 1.4142, 2.5447, 4.0000, 4.0000, 4.0000, 4.0000], 1e-4);
%!test
%! a = [1, 5; 1, 2; 2, 2; 1.5, 1.5; 5, 1; 2 -1.34; 1, -3; 4, -4; -3, 1; 8, 9];
%! b = [1, 1];
%! [idx, D] = knnsearch (a, b, 'K', 5, 'NSMethod', 'kdtree', 'includeties', false);
%! assert_equal (iscell (idx), false);
%! assert_equal (iscell (D), false)
%! assert_equal (idx, [4, 2, 3, 6, 1]);
%! assert_equal (D, [0.7071, 1.0000, 1.4142, 2.5447, 4.0000], 1e-4);
%!test
%! a = [1, 5; 1, 2; 2, 2; 1.5, 1.5; 5, 1; 2 -1.34; 1, -3; 4, -4; -3, 1; 8, 9];
%! b = [1, 1];
%! [idx, D] = knnsearch (a, b, 'K', 5, 'NSMethod', 'exhaustive', 'includeties', false);
%! assert_equal (iscell (idx), false);
%! assert_equal (iscell (D), false)
%! assert_equal (idx, [4, 2, 3, 6, 1]);
%! assert_equal (D, [0.7071, 1.0000, 1.4142, 2.5447, 4.0000], 1e-4);
%!test
%! load fisheriris
%! a = meas;
%! b = min (meas);
%! [idx, D] = knnsearch (a, b, 'K', 5, 'NSMethod', 'kdtree');
%! assert_equal (idx, [42, 9, 14, 39, 13]);
%! assert_equal (D, [0.5099, 0.9950, 1.0050, 1.0536, 1.1874], 1e-4);
%!test
%! load fisheriris
%! a = meas;
%! b = mean (meas);
%! [idx, D] = knnsearch (a, b, 'K', 5, 'NSMethod', 'kdtree');
%! assert_equal (idx, [65, 83, 89, 72, 100]);
%! assert_equal (D, [0.3451, 0.3869, 0.4354, 0.4481, 0.4625], 1e-4);
%!test
%! load fisheriris
%! a = meas;
%! b = max (meas);
%! [idx, D] = knnsearch (a, b, 'K', 5, 'NSMethod', 'kdtree');
%! assert_equal (idx, [118, 132, 110, 106, 136]);
%! assert_equal (D, [0.7280, 0.9274, 1.3304, 1.5166, 1.6371], 1e-4);
%!
%!test
%! load fisheriris
%! a = meas;
%! b = max (meas);
%! [idx, D] = knnsearch (a, b, 'K', 5, 'includeties', true);
%! assert_equal (iscell (idx), true);
%! assert_equal (iscell (D), true);
%! assert_equal (cell2mat (idx), [118, 132, 110, 106, 136]);
%! assert_equal (cell2mat (D), [0.7280, 0.9274, 1.3304, 1.5166, 1.6371], 1e-4);

%!test  # IncludeTies gives a row per cell, whichever method is used
%! a = [1, 5; 1, 2; 2, 2; 1.5, 1.5; 5, 1; 2 -1.34; 1, -3; 4, -4; -3, 1; 8, 9];
%! b = [1, 1];
%! [ik, dk] = knnsearch (a, b, 'K', 5, 'NSMethod', 'kdtree', 'includeties', true);
%! [ie, de] = knnsearch (a, b, 'K', 5, 'NSMethod', 'exhaustive', 'includeties', true);
%! assert_equal (size (ik{1}), [1, 8]);
%! assert_equal (size (dk{1}), [1, 8]);
%! assert_equal (ik{1}, ie{1});
%! assert_equal (dk{1}, de{1}, 1e-12);

%!test  # the cell array itself is one column, as MATLAB returns
%! a = [1, 5; 1, 2; 2, 2; 1.5, 1.5; 5, 1; 2 -1.34; 1, -3; 4, -4; -3, 1; 8, 9];
%! [idx, D] = knnsearch (a, [1, 1; 2, 2], 'K', 3, 'includeties', true);
%! assert_equal (size (idx), [2, 1]);
%! assert_equal (size (D), [2, 1]);
%! assert_equal (rows (idx{1}), 1);
%! assert_equal (rows (idx{2}), 1);

%!test
%! [idx, D] = knnsearch ([1, 2; 3, 4; 5, 6], [1, 2], 'K', 5);
%! assert_equal (idx, [1, 2, 3]);
%! assert_equal (D, [0, 2*sqrt(2), 4*sqrt(2)], 1e-14);

## An empty X or Y returns empty, as R2024a does, rather than raising: the
## shape is rows (Y) by K, K being already capped at rows (X).
%!test
%! [idx, D] = knnsearch (zeros (0, 2), [1, 2; 3, 4], 'K', 3);
%! assert_equal (size (idx), [2, 0]);
%! assert_equal (size (D), [2, 0]);

%!test
%! [idx, D] = knnsearch (zeros (0, 2), [1, 2], 'NSMethod', 'exhaustive');
%! assert_equal (size (idx), [1, 0]);
%! assert_equal (size (D), [1, 0]);

%!test
%! [idx, D] = knnsearch ([1, 2; 3, 4], zeros (0, 2), 'K', 3);
%! assert_equal (size (idx), [0, 2]);
%! assert_equal (size (D), [0, 2]);

%!test
%! [idx, D] = knnsearch (zeros (0, 2), zeros (0, 2), 'K', 3);
%! assert_equal (size (idx), [0, 0]);
%! assert_equal (size (D), [0, 0]);

%!test
%! [idx, D] = knnsearch (zeros (0, 2), [1, 2; 3, 4], 'K', 3, ...
%!                       'IncludeTies', true);
%! assert_equal (size (idx), [2, 1]);
%! assert_equal (idx{1}, zeros (1, 0));
%! assert_equal (D{2}, zeros (1, 0));

%!test
%! [idx, D] = knnsearch (single (zeros (0, 2)), [1, 2]);
%! assert_equal (class (idx), 'double');
%! assert_equal (class (D), 'single');

## A Minkowski exponent of Inf is the Chebychev distance, as in MATLAB R2026b,
## with every search method and with ties, which both queries have.
%!shared X, Y
%! X = [1, 2; 4, 6; 0, 0; 3, 1; 5, 5; 2, 3];
%! Y = [1, 1; 4, 4];
%!test
%! [idx, D] = knnsearch (X, Y, 'K', 2, 'Distance', 'minkowski', 'P', Inf, ...
%!                       'NSMethod', 'kdtree');
%! assert_equal (idx, [1, 3; 5, 2]);
%! assert_equal (D, [1, 1; 1, 2]);
%!test
%! [idx, D] = knnsearch (X, Y, 'K', 2, 'Distance', 'minkowski', 'P', Inf, ...
%!                       'NSMethod', 'exhaustive');
%! assert_equal (idx, [1, 3; 5, 2]);
%! assert_equal (D, [1, 1; 1, 2]);
%!test
%! [idx, D] = knnsearch (X, Y, 'K', 1, 'Distance', 'minkowski', 'P', Inf, ...
%!                       'IncludeTies', true, 'NSMethod', 'kdtree');
%! assert_equal (idx, {[1, 3]; 5});
%! assert_equal (D, {[1, 1]; 1});
%!test
%! [idx, D] = knnsearch (X, Y, 'K', 1, 'Distance', 'minkowski', 'P', Inf, ...
%!                       'IncludeTies', true, 'NSMethod', 'exhaustive');
%! assert_equal (idx, {[1, 3]; 5});
%! assert_equal (D, {[1, 1]; 1});
%!test
%! [idx, D] = knnsearch (X, Y, 'K', 2, 'Distance', 'minkowski', 'P', Inf);
%! [idxc, Dc] = knnsearch (X, Y, 'K', 2, 'Distance', 'chebychev');
%! assert_equal ({idx, D}, {idxc, Dc});

## A row holding a NaN is at distance NaN and comes last, in row order, as in
## MATLAB R2024a.  The kd-tree measured the Chebychev distance over the other
## coordinates, and lost such a row from the tree where it split on the NaN.
%!test
%! Xn = [1, Inf; 4, 6; 0, Inf; NaN, 1; 2, 2];
%! [idx, D] = knnsearch (Xn, [1, 1], 'K', 5, 'Distance', 'chebychev');
%! assert_equal (idx, [5, 2, 1, 3, 4]);
%! assert_equal (D, [1, 5, Inf, Inf, NaN]);
%!test
%! Xn = [1, Inf; 4, 6; 0, Inf; NaN, 1; 2, 2];
%! [idx, D] = knnsearch (Xn, [1, 1], 'K', 5, 'Distance', 'chebychev', ...
%!                       'NSMethod', 'exhaustive');
%! assert_equal (idx, [5, 2, 1, 3, 4]);
%! assert_equal (D, [1, 5, Inf, Inf, NaN]);
%!test
%! Xg = [(1:60)', (1:60)'];
%! Xg(7, 1) = NaN;  Xg(30, 2) = NaN;  Xg(45, :) = NaN;
%! [idx, D] = knnsearch (Xg, [10, 10], 'K', 60);
%! assert_equal (idx(55:60), [58, 59, 60, 7, 30, 45]);
%! assert_equal (D(55:60), [sqrt([4608, 4802, 5000]), NaN, NaN, NaN], 1e-14);
%!test
%! Xg = [(1:60)', (1:60)'];
%! Xg(7, 1) = NaN;  Xg(30, 2) = NaN;  Xg(45, :) = NaN;
%! idx = knnsearch (Xg, [10, 10], 'K', 58);
%! assert_equal (idx(55:58), [58, 59, 60, 7]);
%!test
%! Xg = [(1:60)', (1:60)'];
%! Xg(7, 1) = NaN;  Xg(30, 2) = NaN;  Xg(45, :) = NaN;
%! [idx, D] = knnsearch (Xg, [10, 10], 'K', 60, 'Distance', 'chebychev');
%! assert_equal (idx(55:60), [58, 59, 60, 7, 30, 45]);
%! assert_equal (D(55:60), [48, 49, 50, NaN, NaN, NaN]);
%!test
%! Xg = [(1:60)', (1:60)'];
%! Xg(7, 1) = NaN;  Xg(30, 2) = NaN;  Xg(45, :) = NaN;
%! [idx, D] = knnsearch (Xg, [NaN, 10], 'K', 3);
%! assert_equal (idx, [1, 2, 3]);
%! assert_equal (D, [NaN, NaN, NaN]);
%!test
%! ## Inf - Inf is NaN, and so is the Chebychev distance, as for every other
%! ## metric and on both methods; MATLAB R2024a's exhaustive search passes
%! ## over it and gives [1, 2, 3] at distances [1, Inf, Inf].
%! [idx, D] = knnsearch ([1, Inf; 1, -Inf; 1, 5], [0, Inf], 'K', 3, ...
%!                       'Distance', 'chebychev');
%! assert_equal (idx, [2, 3, 1]);
%! assert_equal (D, [Inf, Inf, NaN]);
%!test
%! [idx, D] = knnsearch ([1, Inf; 1, -Inf; 1, 5], [0, Inf], 'K', 3, ...
%!                       'Distance', 'chebychev', 'NSMethod', 'exhaustive');
%! assert_equal (idx, [2, 3, 1]);
%! assert_equal (D, [Inf, Inf, NaN]);
%!test
%! [idx, D] = knnsearch ([1, Inf; 1, -Inf; 1, 5], [0, Inf], 'K', 3);
%! assert_equal (idx, [2, 3, 1]);
%! assert_equal (D, [Inf, Inf, NaN]);
%!test
%! ## A query and a split at the same infinity put the splitting plane at NaN,
%! ## which bounds nothing: rows 1 and 4 are both at Inf and the earlier row
%! ## comes first, as in the exhaustive search.  The far side went unsearched.
%! X = [-Inf, 4; -Inf, -Inf; 1, -Inf; 2, 1];
%! assert_equal (knnsearch (X, [3, -Inf], 'BucketSize', 1), 1);
%! assert_equal (knnsearch (X, [3, -Inf], 'NSMethod', 'exhaustive'), 1);
%!test
%! ## A NaN distance ties nothing, so 'IncludeTies' stops at K there
%! Xn = [1, Inf; 4, 6; 0, Inf; NaN, 1; 2, 2];
%! [idx, D] = knnsearch (Xn, [3, 3], 'K', 5, 'IncludeTies', true);
%! assert_equal (idx, {[5, 2, 1, 3, 4]});
%! assert_equal (D, {[sqrt(2), sqrt(10), Inf, Inf, NaN]});
%!test
%! Xn = [1, Inf; 4, 6; 0, Inf; NaN, 1; 2, 2];
%! [idx, D] = knnsearch (Xn, [3, 3], 'K', 5, 'IncludeTies', true, ...
%!                       'NSMethod', 'exhaustive');
%! assert_equal (idx, {[5, 2, 1, 3, 4]});
%! assert_equal (D, {[sqrt(2), sqrt(10), Inf, Inf, NaN]});
%!test
%! Xg = [(1:60)', (1:60)'];
%! Xg(7, 1) = NaN;  Xg(30, 2) = NaN;  Xg(45, :) = NaN;
%! idx = knnsearch (Xg, [10, 10], 'K', 58, 'IncludeTies', true);
%! assert_equal (idx{1}(55:end), [58, 59, 60, 7]);
%!test
%! Xg = [(1:60)', (1:60)'];
%! Xg(7, 1) = NaN;  Xg(30, 2) = NaN;  Xg(45, :) = NaN;
%! idx = knnsearch (Xg, [10, 10], 'K', 58, 'IncludeTies', true, ...
%!                  'NSMethod', 'exhaustive');
%! assert_equal (idx{1}(55:end), [58, 59, 60, 7]);
%!test
%! Xg = [(1:60)', (1:60)'];
%! Xg(7, 1) = NaN;  Xg(30, 2) = NaN;  Xg(45, :) = NaN;
%! idx = knnsearch (Xg, [NaN, 10], 'K', 2, 'IncludeTies', true);
%! assert_equal (idx, {[1, 2]});
%!test  # the metric in any letter case with 'Cov'
%! [idx, D] = knnsearch ([0, 0; 3, 4; 1, 1], [0, 0], 'K', 3, ...
%!                        'Distance', 'Mahalanobis', 'Cov', [4, 0; 0, 1]);
%! assert_equal (idx, [1, 3, 2]);
%! assert_equal (D, [0, 1.118033988749895, 4.272001872658765], 1e-14);

## Test input validation
## Neighbours at equal distance come in row order, as R2024a returns them,
## and the K-th neighbour is the earlier of two tied rows.
%!test
%! load fisheriris
%! X = meas(1:130,[1, 3]);
%! [idx, D] = knnsearch (X, [6.3, 4.9], 'K', 5);
%! assert_equal (idx, [73, 124, 127, 57, 128]);
%! assert_equal (D(4), D(5));
%! assert_equal (knnsearch (X, [6.3, 4.9], 'K', 4), [73, 124, 127, 57]);
%! idx = knnsearch (X, [6.3, 4.9], 'K', 4, 'NSMethod', 'exhaustive');
%! assert_equal (idx, [73, 124, 127, 57]);
%!error<knnsearch: too few input arguments.> knnsearch (1)
%!error<knnsearch: number of columns in X and Y must match.> ...
%! knnsearch (ones (4, 5), ones (4))
%!error<knnsearch: invalid NAME in optional pairs of arguments.> ...
%! knnsearch (ones (4, 2), ones (3, 2), 'Distance', 'euclidean', 'some', 'some')
%!error<knnsearch: only a single distance parameter can be defined.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'scale', ones (1, 5), 'P', 3)
%!error<knnsearch: invalid value of K.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'K', 0)
%!error<knnsearch: invalid value of Minkowski Exponent.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'P', -2)
%!error<knnsearch: invalid value of Minkowski Exponent.> ...
%! knnsearch (ones (4, 2), ones (1, 2), 'Distance', 'minkowski', 'P', NaN)
%!error<knnsearch: 'P' applies only to the minkowski metric.> ...
%! knnsearch (ones (4, 2), ones (1, 2), 'P', 3)
%!error<knnsearch: 'P' applies only to the minkowski metric.> ...
%! knnsearch (ones (4, 2), ones (1, 2), 'P', 3, 'NSMethod', 'exhaustive')
%!error<knnsearch: invalid value in Scale or the size of Scale.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'scale', ones (4,5), 'distance', 'euclidean')
%!error<knnsearch: invalid value in Cov, Cov can only be given for mahalanobis distance.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'cov', ['some' 'some'])
%!error<knnsearch: invalid value in Cov, Cov can only be given for mahalanobis distance.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'cov', ones (4,5), 'distance', 'euclidean')
%!error<knnsearch: invalid value of bucketsize.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'bucketsize', -1)
%!error<knnsearch: invalid value of bucketsize.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'bucketsize', 2.5)
%!error<knnsearch: 'kdtree' cannot be used with the given distance metric.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'NSmethod', 'kdtree', 'distance', 'cosine')
%!error<knnsearch: 'kdtree' cannot be used with the given distance metric.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'NSmethod', 'kdtree', 'distance', 'mahalanobis')
%!error<knnsearch: 'kdtree' cannot be used with the given distance metric.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'NSmethod', 'kdtree', 'distance', 'correlation')
%!error<knnsearch: 'kdtree' cannot be used with the given distance metric.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'NSmethod', 'kdtree', 'distance', 'seuclidean')
%!error<knnsearch: 'kdtree' cannot be used with the given distance metric.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'NSmethod', 'kdtree', 'distance', 'spearman')
%!error<knnsearch: 'kdtree' cannot be used with the given distance metric.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'NSmethod', 'kdtree', 'distance', 'hamming')
%!error<knnsearch: 'kdtree' cannot be used with the given distance metric.> ...
%! knnsearch (ones (4, 5), ones (1, 5), 'NSmethod', 'kdtree', 'distance', 'jaccard')

## Single precision is carried through to the distances, and the indices are
## always double, on both search methods.
%!test
%! X = [1, 2; 3, 4; 5, 6; 7, 8];  Y = [2, 3; 6, 7];
%! for m = {"kdtree", "exhaustive"}
%!   [idx, D] = knnsearch (single (X), single (Y), "K", 2, "NSMethod", m{1});
%!   assert_equal (class (idx), 'double');
%!   assert_equal (class (D), 'single');
%!   [~, Dm] = knnsearch (single (X), Y, "K", 2, "NSMethod", m{1});
%!   assert_equal (class (Dm), 'single');
%!   assert_equal (Dm, D);
%!   [~, Dd] = knnsearch (X, Y, "K", 2, "NSMethod", m{1});
%!   assert_equal (class (Dd), 'double');
%! endfor

## A single neighbour with 'IncludeTies' used to take a shortcut that ignored
## the flag, returning one index as a double where a cell of every tied
## neighbour was promised.  The kd-tree path was unaffected.
%!test
%! X = [0, 0; 0, 0; 1, 1; 1, 1; 2, 2; 2, 2];
%! idx = knnsearch (X, [0.5, 0.5], 'k', 1, 'NSMethod', 'exhaustive', ...
%!                  'IncludeTies', true);
%! assert_equal (class (idx), 'cell');
%! assert_equal (sort (idx{1}), [1, 2, 3, 4]);

%!test
%! X = [0, 0; 0, 0; 1, 1; 1, 1; 2, 2; 2, 2];
%! [i1, d1] = knnsearch (X, [0.5, 0.5], 'k', 1, 'NSMethod', 'exhaustive', ...
%!                       'IncludeTies', true);
%! [i2, d2] = knnsearch (X, [0.5, 0.5], 'k', 1, 'NSMethod', 'kdtree', ...
%!                       'IncludeTies', true);
%! assert_equal (sort (i1{1}), sort (i2{1}));
%! assert_equal (sort (d1{1}), sort (d2{1}), 1e-12);
