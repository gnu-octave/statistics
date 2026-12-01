## Copyright (C) 2026 Andreas Bertsatos <abertsatos@biol.uoa.gr>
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
## @deftypefn  {statistics} {@var{idx} =} fsrmrmr (@var{Tbl}, @var{ResponseVarName})
## @deftypefnx {statistics} {@var{idx} =} fsrmrmr (@var{Tbl}, @var{formula})
## @deftypefnx {statistics} {@var{idx} =} fsrmrmr (@var{Tbl}, @var{Y})
## @deftypefnx {statistics} {@var{idx} =} fsrmrmr (@var{X}, @var{Y})
## @deftypefnx {statistics} {@var{idx} =} fsrmrmr (@dots{}, @var{name}, @var{value})
## @deftypefnx {statistics} {[@var{idx}, @var{scores}] =} fsrmrmr (@dots{})
##
## Rank the predictors for regression by minimum redundancy and maximum
## relevance.
##
## @code{@var{idx} = fsrmrmr (@var{X}, @var{Y})} ranks the predictors, the
## columns of the matrix @var{X}, by how much they tell about the response
## @var{Y} and how little they repeat each other, both measured by mutual
## information.  @var{idx} is a row vector of column indices, from the most
## important predictor to the least.
##
## @var{X} is a real matrix of type double or single with one row per
## observation, and @var{Y} a real vector of type double or single with one
## value per row of @var{X}.  An observation whose response is NaN is left
## out.
##
## @code{@var{idx} = fsrmrmr (@var{Tbl}, @var{ResponseVarName})} takes the
## predictors and the response from the table @var{Tbl}:
## @var{ResponseVarName} names the variable holding the response and every
## other variable is a predictor.  @code{@var{idx} = fsrmrmr (@var{Tbl},
## @var{formula})} names them with a model formula instead,
## @qcode{'Y ~ x1 + x2'}, which holds main effects only, and ranks only the
## predictors it names, @var{idx} indexing them in the order the table holds
## them.  @code{@var{idx} = fsrmrmr (@var{Tbl}, @var{Y})} takes the predictors
## from the table and the response from @var{Y}.  A logical, categorical, text
## or string variable of the table is a categorical predictor; an ordinal
## categorical one is continuous, its categories in their order.
##
## @code{[@var{idx}, @var{scores}] = fsrmrmr (@dots{})} also returns the score
## of each predictor, a row vector in the order of the predictors.  The score
## is the value on which the predictor was chosen, as described below, so a
## larger score marks a more important predictor when it was chosen, but the
## scores need not decrease along @var{idx}.
##
## The relevance of a predictor is its mutual information with the response,
## and its redundancy the mean of its mutual information with each predictor
## already ranked.  The predictors are ranked in six steps, after Ding and
## Peng:
##
## @enumerate
## @item The predictor of largest relevance is ranked first.  Its score is its
## relevance.
## @item Of the predictors left, those of nonzero relevance and zero redundancy
## are ranked next, the one of largest relevance first.  Each scores its
## relevance.
## @item Step 2 is repeated until no such predictor is left.
## @item Of the predictors left, the one of nonzero relevance whose relevance
## divided by its redundancy is the largest is ranked next.  It scores that
## quotient.
## @item Step 4 is repeated until every predictor left has zero relevance.
## @item The predictors of zero relevance are ranked last, in the order of the
## columns, each scoring 0.
## @end enumerate
##
## Predictors of equal value keep the order of the columns at every step.
##
## Mutual information is in nats.  Between two categorical predictors it is
## the plain estimate from their table of weighted counts.  Where one variable
## is continuous, as the response always is, it is the adaptive partitioning
## estimate of Darbellay and Vajda.  The continuous variables are replaced by
## their ranks, so the estimate does not change under an increasing
## transformation of either.  The observations are divided into rectangular
## cells, starting from a single cell, and a cell is split into 2 by 2 cells
## while it shows dependence.  A cell is tested by dividing it at the
## quantiles of the strips it spans into 2 by 2 and into 4 by 4 parts and
## comparing the weighted count of each part with the count the strips
## predict, by a chi-square statistic with 3 and 15 degrees of freedom at the
## 3% level; the cell stays whole only when neither statistic is significant.
## The estimate is then the sum over the cells of
## @math{P(A,B) log (P(A,B) / (P(A) P(B)))}, @math{P(A)} and @math{P(B)}
## being the shares of the strips the cell spans.  A categorical predictor is
## not divided: its categories are its strips, and the cells along each
## category are tested and split on their own, with 1 and 3 degrees of
## freedom.  Equal values are never parted, the quantiles moving to the
## nearest change of value.
##
## Each estimate uses the observations known for both of its variables, their
## weights scaled to sum to the number of those observations; the quantiles
## and the counts are taken by weight.
##
## The following @qcode{Name-Value} pairs are supported:
##
## @multitable @columnfractions 0.3 0.7
## @headitem @var{Name} @tab @var{Value}
##
## @item @qcode{'CategoricalPredictors'} @tab The categorical predictors: a
## vector of their indices, a logical vector with one value per predictor, or
## @qcode{'all'}.  With a table they are added to those the table makes
## categorical, and they may also be named.  The default is none for a matrix.
##
## @item @qcode{'UseMissing'} @tab @qcode{false}, the default, to estimate
## each mutual information on the observations known for both variables, or
## @qcode{true} to use every observation, the missing values of a categorical
## predictor forming one more category and those of a continuous predictor
## one more strip, which is never divided but whose cells are split along the
## other variable as the cells of a category are.  MATLAB R2024a documents
## this option but ignores it in @code{fsrmrmr}, scoring every predictor alike
## either way; Octave does what it documents.
##
## @item @qcode{'Verbose'} @tab A nonnegative integer.  The default, 0, prints
## nothing; 1 or more prints the time taken by the mutual information and by
## the ranking.
##
## @item @qcode{'Weights'} @tab The observation weights, a nonnegative finite
## vector of type double or single with one value per row, or with a table the
## name of one of its variables, which is then no predictor.  The default is
## equal weights.
## @end multitable
##
## The option names are not case sensitive but must be given in full.  With a
## matrix, the categorical predictors cannot be named, the predictors having no
## names, as in MATLAB.
##
## MATLAB documents the same six steps and the same estimator, but R2024a
## follows neither exactly.  Its scores depart from the steps once redundancy
## enters.  Its estimator does not test a cell on 4 by 4 parts, so it scores 0
## a categorical predictor whose levels alternate in equal blocks along the
## response, which this estimate finds, and it finds less dependence than this
## estimate on some continuous predictors.  It first cuts a continuous
## variable into 256 bins, which is not done here, and it ranks the predictors
## of zero relevance in random order.
##
## References:
## @enumerate
## @item C. Ding and H. Peng, "Minimum redundancy feature selection from
## microarray gene expression data", Journal of Bioinformatics and
## Computational Biology, 3(2):185-205, 2005.
## @item G. A. Darbellay and I. Vajda, "Estimation of the information by an
## adaptive partitioning of the observation space", IEEE Transactions on
## Information Theory, 45(4):1315-1321, 1999.
## @end enumerate
##
## @seealso{fscmrmr, fsrftest, relieff, sequentialfs}
## @end deftypefn

function [idx, scores] = fsrmrmr (X, Y, varargin)

  if (nargin < 2)
    print_usage ();
  endif

  ## Every option is named; a table brings its own predictor names, which the
  ## call may not set
  optNames = {'CategoricalPredictors', 'UseMissing', 'Verbose', 'Weights'};
  if (mod (numel (varargin), 2) != 0)
    error ("fsrmrmr: optional arguments must be Name-Value pairs.");
  endif
  for k = 1:2:numel (varargin)
    if (! (ischar (varargin{k}) && any (strcmpi (varargin{k}, optNames))))
      if (ischar (varargin{k}))
        error ("fsrmrmr: unknown parameter name '%s'.", varargin{k});
      endif
      error ("fsrmrmr: optional arguments must be Name-Value pairs.");
    endif
  endfor

  ## A table is resolved into the predictor matrix, its categorical columns
  ## and the response; an ordinal column is continuous, as in MATLAB
  catGiven = [];
  if (istable (X))
    tnames = X.Properties.VariableNames;
    [X, Y, args, ~, errmsg] = tableFrame (X, Y, varargin, true);
    if (! isempty (errmsg))
      error ("fsrmrmr: %s", errmsg);
    endif
    [pnames, ~, catGiven, args] = parsePairedArguments ( ...
                   {'PredictorNames', 'ResponseName', ...
                    'CategoricalPredictors'}, {[], [], []}, args);
    ## The predictors are ranked in the order the table holds them, a
    ## formula naming only which, as in MATLAB
    [~, pos] = ismember (pnames, tnames);
    [~, order] = sort (pos);
    X = X(:,order);
    iscatT = false (1, numel (pnames));
    iscatT(catGiven) = true;
    catGiven = find (iscatT(order));
  else
    args = varargin;
  endif
  dfValues = {[], false, 0, []};
  [CatPreds, UseMissing, Verbose, Weights] = ...
                   parsePairedArguments (optNames, dfValues, args);

  ## Predictors and response
  if (! (isfloat (X) && isreal (X) && ismatrix (X) && ! isempty (X)))
    error (strcat ("fsrmrmr: X must be a nonempty real matrix of type", ...
                   " double or single."));
  endif
  X = double (X);
  [n, p] = size (X);
  if (! (isfloat (Y) && isreal (Y) && isvector (Y)))
    error ("fsrmrmr: Y must be a real vector of type double or single.");
  endif
  if (numel (Y) != n)
    error ("fsrmrmr: X and Y must have the same number of observations.");
  endif
  Y = double (Y(:));

  ## Options
  if (! ((islogical (UseMissing) || isnumeric (UseMissing))
         && isscalar (UseMissing) && any (UseMissing == [0, 1])))
    error ("fsrmrmr: 'UseMissing' must be a logical scalar.");
  endif
  UseMissing = logical (UseMissing);
  if (! (isnumeric (Verbose) && isreal (Verbose) && isscalar (Verbose)
         && Verbose >= 0 && Verbose == fix (Verbose)))
    error ("fsrmrmr: 'Verbose' must be a nonnegative integer.");
  endif
  if (isempty (Weights))
    Weights = ones (n, 1);
  else
    errmsg = weightsClass (Weights);
    if (! isempty (errmsg))
      error ("fsrmrmr: %s", errmsg);
    endif
    if (! (isvector (Weights) && numel (Weights) == n))
      error ("fsrmrmr: 'Weights' must have one value per observation.");
    endif
    Weights = double (Weights(:));
    if (! (all (isfinite (Weights)) && all (Weights >= 0)
           && sum (Weights) > 0))
      error (strcat ("fsrmrmr: 'Weights' must be nonnegative, finite and", ...
                     " not all zero."));
    endif
  endif

  ## The categorical predictors: those a table gave and those the call named,
  ## the call naming them by index, by a logical vector or as 'all'
  iscat = false (1, p);
  iscat(catGiven) = true;
  if (! isempty (CatPreds))
    if (ischar (CatPreds) && isrow (CatPreds) && strcmpi (CatPreds, 'all'))
      iscat(:) = true;
    elseif (islogical (CatPreds) && isvector (CatPreds))
      if (numel (CatPreds) != p)
        error (strcat ("fsrmrmr: 'CategoricalPredictors' as a logical", ...
                       " vector must have one value per predictor."));
      endif
      iscat |= CatPreds(:)';
    elseif (isnumeric (CatPreds) && isvector (CatPreds))
      if (! (isreal (CatPreds) && all (CatPreds == fix (CatPreds))
             && all (CatPreds >= 1) && all (CatPreds <= p)))
        error (strcat ("fsrmrmr: 'CategoricalPredictors' must index the", ...
                       " predictors."));
      endif
      iscat(CatPreds) = true;
    else
      error (strcat ("fsrmrmr: 'CategoricalPredictors' must be indices, a", ...
                     " logical vector or 'all'; naming the predictors", ...
                     " needs a table."));
    endif
  endif

  ## A missing response leaves its observation out
  used = ! isnan (Y);
  X = X(used,:);
  Y = Y(used);
  w = Weights(used);

  ## Categorical predictors become category codes, NaN where missing
  for j = find (iscat)
    known = ! isnan (X(:,j));
    [~, ~, X(known,j)] = unique (X(known,j));
  endfor

  tAll = tic ();
  [idx, scores, tMI] = mrmrRank (X, iscat, Y, false, ones (rows (X), 1), ...
                                 w, [], UseMissing);
  if (Verbose >= 1)
    printf ("fsrmrmr: mutual information computed in %g seconds.\n", tMI);
    printf ("fsrmrmr: predictors ranked in %g seconds.\n", toc (tAll) - tMI);
  endif

endfunction

## Test output: a continuous predictor, measured on R2024a
%!shared r40
%! r40 = (1:40)';
%!test  # the diagonal of 16 ranks splits once
%! [idx, s] = fsrmrmr ((1:16)', (1:16)');
%! assert_equal (idx, 1);
%! assert_equal (s, log (2), 1e-15);
%!test
%! [~, s] = fsrmrmr (r40, r40);
%! assert_equal (s, 3 * log (2), 1e-14);
%!test
%! [~, s] = fsrmrmr ((1:100)', (1:100)');
%! assert_equal (s, 2.770248526408403, 1e-14);
%!test  # a decreasing response
%! [~, s] = fsrmrmr (r40, -r40);
%! assert_equal (s, 3 * log (2), 1e-14);
%!test  # rising, then falling from a higher start
%! [~, s] = fsrmrmr (r40, [r40(1:20); 61 - r40(21:40)]);
%! assert_equal (s, 3 * log (2), 1e-14);
%!test  # folded and permuted responses show no dependence
%! [~, s] = fsrmrmr (r40, mod (r40 .^ 2, 11));
%! assert_equal (s, 0);
%! [~, s] = fsrmrmr (mod (r40 .^ 2, 11), r40);
%! assert_equal (s, 0);
%! [~, s] = fsrmrmr (r40, mod (r40 * 7, 41));
%! assert_equal (s, 0);
%! [~, s] = fsrmrmr (r40, repmat ([1:10, 10:-1:1]', 2, 1));
%! assert_equal (s, 0);
%!test  # weights
%! [~, s] = fsrmrmr (r40, r40, 'Weights', 1 + mod (r40, 3));
%! assert_equal (s, 2.075685266545069, 1e-14);
%!test  # the ranking; R2024a scores the fourth 0.184032103584249, half the
%! ## second's 0.368064207168498, where its redundancy is the diagonal's
%! x2 = mod (r40 * 7, 41);
%! x3 = mod (r40 * 13, 41);
%! [idx, s] = fsrmrmr ([x2, r40, x3, 2 * r40], r40 + 0.5 * x2);
%! assert_equal (idx, [2, 4, 1, 3]);
%! assert_equal (s([1, 3]), [0, 0]);
%! assert_equal (s(4), s(2) / (3 * log (2)), 1e-14);
%!test  # an increasing transformation changes nothing
%! y = r40 + 0.5 * mod (r40 * 7, 41);
%! assert_equal (nthargout (2, @fsrmrmr, exp (r40 / 4), y), ...
%!               nthargout (2, @fsrmrmr, r40, y));
%!test  # a constant response
%! [idx, s] = fsrmrmr ([r40, mod(r40, 3)], ones (40, 1));
%! assert_equal (idx, [1, 2]);
%! assert_equal (s, [0, 0]);

## A categorical predictor, measured on R2024a
%!test  # halves of the response
%! [~, s] = fsrmrmr ([ones(20, 1); 2 * ones(20, 1)], r40, ...
%!                   'CategoricalPredictors', 1);
%! assert_equal (s, log (2), 1e-15);
%!test  # alternating rows
%! [~, s] = fsrmrmr (repmat ([1; 2], 20, 1), r40, 'CategoricalPredictors', 1);
%! assert_equal (s, 0);
%!test  # alternating blocks of 10, which R2024a scores 0
%! [~, s] = fsrmrmr (repelem ([1; 2; 1; 2], 10), r40, ...
%!                   'CategoricalPredictors', 1);
%! assert_equal (s, log (2), 1e-15);

## Missing values
%!test  # each estimate on the observations known for both, as in R2024a
%! x = r40;
%! x(21:30) = NaN;
%! [~, s] = fsrmrmr (x, r40);
%! assert_equal (s, 1.384070489873763, 1e-14);
%! x = r40;
%! x(31:40) = NaN;
%! [~, s] = fsrmrmr (x, r40);
%! assert_equal (s, 1.384070489873763, 1e-14);
%!test  # with UseMissing, which R2024a ignores, a strip of missing values
%! x = (1:16)';
%! x(9:16) = NaN;
%! [~, s] = fsrmrmr (x, (1:16)', 'UseMissing', true);
%! assert_equal (s, 0.5 * log (2), 1e-15);
%! [~, s] = fsrmrmr (x, (1:16)');
%! assert_equal (s, 0);
%!test  # and of a categorical predictor one more category
%! x = [ones(10, 1); 2 * ones(10, 1); NaN(20, 1)];
%! [~, s] = fsrmrmr (x, r40, 'CategoricalPredictors', 1, 'UseMissing', true);
%! assert_equal (s, 1.5 * log (2), 1e-15);
%! [~, s] = fsrmrmr (x, r40, 'CategoricalPredictors', 1);
%! assert_equal (s, 0.693147180559946, 1e-14);
%!test  # an observation of missing response is left out
%! y = r40 + 0.5 * mod (r40 * 7, 41);
%! ym = y;
%! ym([3, 17]) = NaN;
%! k = ! isnan (ym);
%! assert_equal (nthargout (2, @fsrmrmr, r40, ym), ...
%!               nthargout (2, @fsrmrmr, r40(k), y(k)));

## The options
%!test  # categorical predictors as a logical vector or 'all'
%! X = [repelem([1; 2], 20), repmat([1; 2], 20, 1)];
%! s1 = nthargout (2, @fsrmrmr, X, r40, 'CategoricalPredictors', [true, true]);
%! s2 = nthargout (2, @fsrmrmr, X, r40, 'CategoricalPredictors', 'all');
%! assert_equal (s1, s2);
%! assert_equal (s1, [log(2), 0], 1e-15);
%!test  # Verbose 0 prints nothing
%! assert_equal (evalc ("fsrmrmr (r40, r40, 'Verbose', 0);"), "");

## A table
%!test  # a categorical variable of a table is a categorical predictor
%! h = categorical (repelem ({'a'; 'b'}, 20));
%! T = table (h, r40);
%! [~, s] = fsrmrmr (T, 'r40');
%! assert_equal (s, log (2), 1e-15);
%!test  # a formula ranks the predictors it names, in the table's order
%! x2 = mod (r40 * 7, 41);
%! y = r40 + 0.5 * x2;
%! T = table (x2, r40, y);
%! [idx, s] = fsrmrmr (T, 'y ~ r40 + x2');
%! assert_equal (idx, [2, 1]);
%! assert_equal (s, nthargout (2, @fsrmrmr, [x2, r40], y));
%!test  # weights named in the table are no predictor
%! w = 1 + mod (r40, 3);
%! T = table (r40, w, r40, 'VariableNames', {'x', 'w', 'y'});
%! [idx, s] = fsrmrmr (T, 'y', 'Weights', 'w');
%! assert_equal (idx, 1);
%! assert_equal (s, 2.075685266545069, 1e-14);

## Test input validation
%!error<Invalid call to fsrmrmr> fsrmrmr (1)
%!error<fsrmrmr: optional arguments must be Name-Value pairs.> ...
%! fsrmrmr ([1; 2], [1; 2], 'Verbose')
%!error<fsrmrmr: optional arguments must be Name-Value pairs.> ...
%! fsrmrmr ([1; 2], [1; 2], 1, 2)
%!error<fsrmrmr: unknown parameter name 'Prior'.> ...
%! fsrmrmr ([1; 2], [1; 2], 'Prior', 'uniform')
%!error<fsrmrmr: X must be a nonempty real matrix of type double or single.> ...
%! fsrmrmr (int8 ([1; 2]), [1; 2])
%!error<fsrmrmr: Y must be a real vector of type double or single.> ...
%! fsrmrmr ([1; 2], {'a'; 'b'})
%!error<fsrmrmr: Y must be a real vector of type double or single.> ...
%! fsrmrmr ([1; 2], int8 ([1; 2]))
%!error<fsrmrmr: X and Y must have the same number of observations.> ...
%! fsrmrmr ([1; 2; 3], [1; 2])
%!error<fsrmrmr: 'UseMissing' must be a logical scalar.> ...
%! fsrmrmr ([1; 2], [1; 2], 'UseMissing', 2)
%!error<fsrmrmr: 'Verbose' must be a nonnegative integer.> ...
%! fsrmrmr ([1; 2], [1; 2], 'Verbose', -1)
%!error<fsrmrmr: 'Verbose' must be a nonnegative integer.> ...
%! fsrmrmr ([1; 2], [1; 2], 'Verbose', 1.5)
%!error<fsrmrmr: 'Weights' must have one value per observation.> ...
%! fsrmrmr ([1; 2], [1; 2], 'Weights', [1; 1; 1])
%!error<fsrmrmr: 'Weights' must be nonnegative, finite and not all zero.> ...
%! fsrmrmr ([1; 2], [1; 2], 'Weights', [1; -1])
%!error<fsrmrmr: 'Weights' must be nonnegative, finite and not all zero.> ...
%! fsrmrmr ([1; 2], [1; 2], 'Weights', [1; Inf])
%!error<fsrmrmr: 'CategoricalPredictors' as a logical vector must have one value per predictor.> ...
%! fsrmrmr ([1; 2], [1; 2], 'CategoricalPredictors', [true, false])
%!error<fsrmrmr: 'CategoricalPredictors' must index the predictors.> ...
%! fsrmrmr ([1; 2], [1; 2], 'CategoricalPredictors', 2)
%!error<fsrmrmr: 'CategoricalPredictors' must be indices, a logical vector or 'all'; naming the predictors needs a table.> ...
%! fsrmrmr ([1; 2], [1; 2], 'CategoricalPredictors', 'x1')
