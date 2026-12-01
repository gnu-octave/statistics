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
## @deftypefn  {statistics} {@var{idx} =} fscmrmr (@var{Tbl}, @var{ResponseVarName})
## @deftypefnx {statistics} {@var{idx} =} fscmrmr (@var{Tbl}, @var{formula})
## @deftypefnx {statistics} {@var{idx} =} fscmrmr (@var{Tbl}, @var{Y})
## @deftypefnx {statistics} {@var{idx} =} fscmrmr (@var{X}, @var{Y})
## @deftypefnx {statistics} {@var{idx} =} fscmrmr (@dots{}, @var{name}, @var{value})
## @deftypefnx {statistics} {[@var{idx}, @var{scores}] =} fscmrmr (@dots{})
##
## Rank the predictors for classification by minimum redundancy and maximum
## relevance.
##
## @code{@var{idx} = fscmrmr (@var{X}, @var{Y})} ranks the predictors, the
## columns of the matrix @var{X}, by how much they tell about the class labels
## @var{Y} and how little they repeat each other, both measured by mutual
## information.  @var{idx} is a row vector of column indices, from the most
## important predictor to the least.
##
## @var{X} is a real matrix of type double or single with one row per
## observation.  @var{Y} holds one class label per row of @var{X}: a numeric
## or logical vector, a categorical vector, a cell array of character vectors,
## a string array, or a character matrix with one row per observation.
##
## @code{@var{idx} = fscmrmr (@var{Tbl}, @var{ResponseVarName})} takes the
## predictors and the class labels from the table @var{Tbl}:
## @var{ResponseVarName} names the variable holding the labels and every other
## variable is a predictor.  @code{@var{idx} = fscmrmr (@var{Tbl},
## @var{formula})} names them with a model formula instead,
## @qcode{'Y ~ x1 + x2'}, which holds main effects only, and ranks only the
## predictors it names, @var{idx} indexing them in the order the table holds
## them.  @code{@var{idx} = fscmrmr (@var{Tbl}, @var{Y})} takes the predictors
## from the table and the labels from @var{Y}.  A logical, categorical, text
## or string variable of the table is a categorical predictor; an ordinal
## categorical one is continuous, its categories in their order.
##
## @code{[@var{idx}, @var{scores}] = fscmrmr (@dots{})} also returns the score
## of each predictor, a row vector in the order of the predictors.  The score
## is the value on which the predictor was chosen, as described below, so a
## larger score marks a more important predictor when it was chosen, but the
## scores need not decrease along @var{idx}.
##
## The relevance of a predictor is its mutual information with the class
## labels, and its redundancy the mean of its mutual information with each
## predictor already ranked.  The predictors are ranked in six steps, after
## Ding and Peng:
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
## Mutual information is in nats.  Between two categorical variables it is the
## plain estimate from their table of weighted counts.  Where one variable is
## continuous it is the adaptive partitioning estimate of Darbellay and Vajda.
## The continuous variables are replaced by their ranks, so the estimate does
## not change under an increasing transformation of either.  The observations
## are divided into rectangular cells, starting from a single cell, and a cell
## is split into 2 by 2 cells while it shows dependence.  A cell is tested by
## dividing it at the quantiles of the strips it spans into 2 by 2 and into
## 4 by 4 parts and comparing the weighted count of each part with the count
## the strips predict, by a chi-square statistic with 3 and 15 degrees of
## freedom at the 3% level; the cell stays whole only when neither statistic
## is significant.  The estimate is then the sum over the cells of
## @math{P(A,B) log (P(A,B) / (P(A) P(B)))}, @math{P(A)} and @math{P(B)}
## being the shares of the strips the cell spans.  A categorical variable is
## not divided: its categories are its strips, and the cells along each
## category are tested and split on their own, with 1 and 3 degrees of
## freedom.  Equal values are never parted, the quantiles moving to the
## nearest change of value.
##
## Each estimate uses the observations known for both of its variables.
## Their weights are scaled within each class so that the class carries its
## prior probability, and over all so that they sum to the number of those
## observations; the quantiles and the counts are taken by weight.  The
## empirical prior, the default, is the weighted share of each class among
## those observations, which leaves the weights as given.  An observation
## whose class label is missing is left out of every estimate.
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
## @item @qcode{'ClassNames'} @tab The classes to use, in the type of @var{Y}.
## Observations of other classes are left out, and the order of the names is
## the order of a @qcode{'Prior'} vector.  The default is every class of
## @var{Y}, sorted.
##
## @item @qcode{'Prior'} @tab The prior probabilities of the classes:
## @qcode{'empirical'}, the default; @qcode{'uniform'}; a vector with one
## nonnegative value per class, in the order of the classes; or a structure
## with the fields @qcode{ClassNames} and @qcode{ClassProbs}.  The values are
## normalized to sum to 1.
##
## @item @qcode{'UseMissing'} @tab @qcode{false}, the default, to estimate
## each mutual information on the observations known for both variables, or
## @qcode{true} to use every observation, the missing values of a categorical
## predictor forming one more category and those of a continuous predictor
## one more strip, which is never divided.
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
## follows neither exactly.  Its scores and its order depart from the steps
## once redundancy enters, at times ranking a predictor of nonzero relevance
## after those of none.  Its estimator does not test a cell on 4 by 4 parts,
## so it scores 0 a predictor whose classes alternate in equal blocks, which
## this estimate finds, and it falls short of the class entropy on some
## predictors that separate the classes.  It first cuts a continuous variable
## into 256 bins, which is not done here, and it ranks the predictors of zero
## relevance in random order.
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
## @seealso{fscchi2, fsrftest, relieff, sequentialfs}
## @end deftypefn

function [idx, scores] = fscmrmr (X, Y, varargin)

  if (nargin < 2)
    print_usage ();
  endif

  ## Every option is named; a table brings its own predictor names, which the
  ## call may not set
  optNames = {'CategoricalPredictors', 'ClassNames', 'Prior', ...
              'UseMissing', 'Verbose', 'Weights'};
  if (mod (numel (varargin), 2) != 0)
    error ("fscmrmr: optional arguments must be Name-Value pairs.");
  endif
  for k = 1:2:numel (varargin)
    if (! (ischar (varargin{k}) && any (strcmpi (varargin{k}, optNames))))
      if (ischar (varargin{k}))
        error ("fscmrmr: unknown parameter name '%s'.", varargin{k});
      endif
      error ("fscmrmr: optional arguments must be Name-Value pairs.");
    endif
  endfor

  ## A table is resolved into the predictor matrix, its categorical columns
  ## and the response; an ordinal column is continuous, as in MATLAB
  catGiven = [];
  if (istable (X))
    tnames = X.Properties.VariableNames;
    [X, Y, args, ~, errmsg] = tableFrame (X, Y, varargin, true);
    if (! isempty (errmsg))
      error ("fscmrmr: %s", errmsg);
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
  dfValues = {[], [], 'empirical', false, 0, []};
  [CatPreds, ClassNames, Prior, UseMissing, Verbose, Weights] = ...
                   parsePairedArguments (optNames, dfValues, args);

  ## Predictors and response
  if (! (isfloat (X) && isreal (X) && ismatrix (X) && ! isempty (X)))
    error (strcat ("fscmrmr: X must be a nonempty real matrix of type", ...
                   " double or single."));
  endif
  X = double (X);
  [n, p] = size (X);
  if (isempty (Y) || rows (Y) != n || (! ischar (Y) && ! isvector (Y)))
    error ("fscmrmr: X and Y must have the same number of observations.");
  endif

  ## Options
  if (! ((islogical (UseMissing) || isnumeric (UseMissing))
         && isscalar (UseMissing) && any (UseMissing == [0, 1])))
    error ("fscmrmr: 'UseMissing' must be a logical scalar.");
  endif
  UseMissing = logical (UseMissing);
  if (! (isnumeric (Verbose) && isreal (Verbose) && isscalar (Verbose)
         && Verbose >= 0 && Verbose == fix (Verbose)))
    error ("fscmrmr: 'Verbose' must be a nonnegative integer.");
  endif
  if (isempty (Weights))
    Weights = ones (n, 1);
  else
    errmsg = weightsClass (Weights);
    if (! isempty (errmsg))
      error ("fscmrmr: %s", errmsg);
    endif
    if (! (isvector (Weights) && numel (Weights) == n))
      error ("fscmrmr: 'Weights' must have one value per observation.");
    endif
    Weights = double (Weights(:));
    if (! (all (isfinite (Weights)) && all (Weights >= 0)
           && sum (Weights) > 0))
      error (strcat ("fscmrmr: 'Weights' must be nonnegative, finite and", ...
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
        error (strcat ("fscmrmr: 'CategoricalPredictors' as a logical", ...
                       " vector must have one value per predictor."));
      endif
      iscat |= CatPreds(:)';
    elseif (isnumeric (CatPreds) && isvector (CatPreds))
      if (! (isreal (CatPreds) && all (CatPreds == fix (CatPreds))
             && all (CatPreds >= 1) && all (CatPreds <= p)))
        error (strcat ("fscmrmr: 'CategoricalPredictors' must index the", ...
                       " predictors."));
      endif
      iscat(CatPreds) = true;
    else
      error (strcat ("fscmrmr: 'CategoricalPredictors' must be indices, a", ...
                     " logical vector or 'all'; naming the predictors", ...
                     " needs a table."));
    endif
  endif

  ## The classes, sorted or in the order ClassNames gives them.  A missing
  ## label leaves its observation out, and so does a class ClassNames omits.
  rowsKept = ! isnan (grp2idx (Y));
  Yk = Y(rowsKept,:);
  if (! isempty (ClassNames))
    [~, errmsg] = namedClasses (uniqueLabels (Yk), ClassNames);
    if (! isempty (errmsg))
      error ("fscmrmr: %s", errmsg);
    endif
  endif
  [C, gY] = classOrder (Yk, ClassNames);
  K = classCount (C);
  inC = gY > 0;
  used = find (rowsKept);
  used = used(inC);
  gY = gY(inC);
  X = X(used,:);
  w = Weights(used);

  ## The prior: empirical is taken per estimate, from the observations it
  ## uses; any other is the same for every estimate
  if (isstruct (Prior))
    Prior = priorFromStruct (Prior, C, 'fscmrmr');
  elseif (ischar (Prior) && isrow (Prior) && strcmpi (Prior, 'uniform'))
    Prior = ones (1, K) / K;
  elseif (ischar (Prior) && isrow (Prior) && strcmpi (Prior, 'empirical'))
    Prior = [];
  elseif (isnumeric (Prior) && isvector (Prior))
    if (numel (Prior) != K)
      error ("fscmrmr: 'Prior' must have one value per class.");
    endif
    if (! (isreal (Prior) && all (isfinite (Prior)) && all (Prior >= 0)
           && sum (Prior) > 0))
      error (strcat ("fscmrmr: 'Prior' must be nonnegative, finite and not", ...
                     " all zero."));
    endif
    Prior = double (Prior(:)') / sum (Prior);
  else
    error (strcat ("fscmrmr: 'Prior' must be 'empirical', 'uniform', a", ...
                   " numeric vector or a structure."));
  endif

  ## Categorical predictors become category codes, NaN where missing
  for j = find (iscat)
    known = ! isnan (X(:,j));
    [~, ~, X(known,j)] = unique (X(known,j));
  endfor

  ## Relevance of every predictor
  tAll = tic ();
  tMI = 0;
  rel = zeros (1, p);
  for j = 1:p
    t = tic ();
    rel(j) = pairInfo (X(:,j), iscat(j), gY, true, gY, w, Prior, UseMissing);
    tMI += toc (t);
  endfor

  ## Ranking in the six steps; the redundancy of a predictor left is the sum
  ## of its mutual information with those ranked, divided by their number
  scores = zeros (1, p);
  idx = zeros (1, 0);
  left = 1:p;
  redSum = zeros (1, p);
  if (any (rel > 0))
    [~, j] = max (rel);
    scores(j) = rel(j);
    idx(end+1) = j;
    left(left == j) = [];
  endif
  while (any (rel(left) > 0))
    ## Mutual information of each relevant predictor left with the last
    ## predictor ranked
    jl = idx(end);
    for j = left(rel(left) > 0)
      t = tic ();
      redSum(j) += pairInfo (X(:,j), iscat(j), X(:,jl), iscat(jl), gY, ...
                             w, Prior, UseMissing);
      tMI += toc (t);
    endfor
    cand = left(rel(left) > 0);
    red = redSum(cand) / numel (idx);
    free = red == 0;
    if (any (free))
      cand = cand(free);
      [~, k] = max (rel(cand));
      scores(cand(k)) = rel(cand(k));
    else
      miq = rel(cand) ./ red;
      [~, k] = max (miq);
      scores(cand(k)) = miq(k);
    endif
    idx(end+1) = cand(k);
    left(left == cand(k)) = [];
  endwhile
  idx = [idx, left];

  if (Verbose >= 1)
    printf ("fscmrmr: mutual information computed in %g seconds.\n", tMI);
    printf ("fscmrmr: predictors ranked in %g seconds.\n", toc (tAll) - tMI);
  endif

endfunction

## Mutual information of two variables, each categorical (codes 1, 2, ...)
## or continuous, NaN where missing, on the observations of class gY with
## weights w, each class carrying its prior when one is given
function I = pairInfo (a, acat, b, bcat, gY, w, Prior, UseMissing)

  ## Observations used and their weights, summing to their number
  if (UseMissing)
    use = true (rows (a), 1);
  else
    use = ! (isnan (a) | isnan (b));
  endif
  a = a(use);
  b = b(use);
  wt = w(use);
  gt = gY(use);
  if (! isempty (Prior))
    for k = 1:numel (Prior)
      m = gt == k;
      if (any (m) && sum (wt(m)) > 0)
        wt(m) = Prior(k) * wt(m) / sum (wt(m));
      endif
    endfor
  endif
  if (! (sum (wt) > 0))
    I = 0;
    return;
  endif
  wt = wt / sum (wt) * numel (wt);

  ## The missing values of a categorical variable are one more category
  if (acat)
    a(isnan (a)) = max ([0; a]) + 1;
  endif
  if (bcat)
    b(isnan (b)) = max ([0; b]) + 1;
  endif

  if (acat && bcat)
    I = plainInfo (a, b, wt);
  elseif (bcat)
    I = stripInfo (a, b, wt);
  elseif (acat)
    I = stripInfo (b, a, wt);
  else
    I = cellInfo (a, b, wt);
  endif

  ## What rounding leaves of an exact zero is zero
  if (I < 1e-12)
    I = 0;
  endif

endfunction

## The plain estimate from the table of weighted counts
function I = plainInfo (a, b, wt)

  P = accumarray ([a, b], wt);
  P /= sum (P(:));
  Q = sum (P, 2) * sum (P, 1);
  k = P > 0;
  I = sum (P(k) .* log (P(k) ./ Q(k)));

endfunction

## A continuous variable x against a categorical one g: the categories are
## the strips of g, and the cells along each are tested and split on their
## own; the missing values of x are one more strip, never divided
function I = stripInfo (x, g, wt)

  W = sum (wt);
  L = max (g);
  pg = accumarray (g, wt, [L, 1]) / W;
  I = 0;

  ## The strip of missing values
  miss = isnan (x);
  if (any (miss))
    pm = sum (wt(miss)) / W;
    Pm = accumarray (g(miss), wt(miss), [L, 1]) / W;
    k = Pm > 0;
    I += sum (Pm(k) .* log (Pm(k) ./ (pm * pg(k))));
  endif

  ## The known values in order, their cumulative weights, and the positions
  ## before which a cut may fall, where the value changes
  [xs, o] = sort (x(! miss));
  gs = g(! miss)(o);
  ws = wt(! miss)(o);
  nk = numel (xs);
  if (nk == 0)
    return;
  endif
  cw = [0; cumsum(ws)];
  okcut = [true; diff(xs) > 0; true];
  thr = chi2inv (0.97, [1, 3]);

  for lev = 1:L
    if (pg(lev) == 0)
      continue;
    endif
    stack = [1, nk];
    while (! isempty (stack))
      lo = stack(end,1);
      hi = stack(end,2);
      stack(end,:) = [];
      sw = cw(hi+1) - cw(lo);
      inLev = find (gs(lo:hi) == lev) + lo - 1;
      m = sum (ws(inLev));
      if (m == 0)
        continue;
      endif

      ## Tested on 2 and on 4 parts at the quantiles of the strip
      split = false;
      for s = [2, 4]
        e = stripCuts (lo, hi, s, cw, ws, okcut);
        if (numel (unique (e)) < 3)
          continue;
        endif
        N = zeros (s, 1);
        for i = 1:s
          N(i) = sum (ws(inLev(inLev >= e(i) & inLev < e(i+1))));
        endfor
        E = m * (cw(e(2:end)) - cw(e(1:end-1))) / sw;
        k = E > 0;
        if (sum ((N(k) - E(k)) .^ 2 ./ E(k)) > thr(s / 2))
          split = true;
          break;
        endif
      endfor

      e = stripCuts (lo, hi, 2, cw, ws, okcut);
      if (split && e(2) > lo && e(2) <= hi)
        stack = [stack; lo, e(2)-1; e(2), hi];
      else
        I += (m / W) * log (m / (sw * pg(lev)));
      endif
    endwhile
  endfor

endfunction

## Two continuous variables: the rectangular cells of their ranks, each
## tested on 2 by 2 and 4 by 4 parts at the quantiles of the strips it spans
## and split 2 by 2 while dependent; the missing values of either are one
## more strip, never divided
function I = cellInfo (a, b, wt)

  W = sum (wt);
  I = 0;
  ka = ! isnan (a);
  kb = ! isnan (b);

  ## The cells along the strips of missing values
  pa = [sum(wt(ka)), sum(wt(! ka))] / W;
  pb = [sum(wt(kb)), sum(wt(! kb))] / W;
  for c = [1, 2, 2; 2, 1, 2]
    P = sum (wt((ka != (c(1) == 2)) & (kb != (c(2) == 2)))) / W;
    if (P > 0)
      I += P * log (P / (pa(c(1)) * pb(c(2))));
    endif
  endfor

  ## Positions of the known values in order along each variable, the strips
  ## taking in every observation known for that variable
  [as, oa] = sort (a(ka));
  wa = wt(ka)(oa);
  ra = zeros (rows (a), 1);
  ra(find (ka)(oa)) = 1:numel (oa);
  [bs, ob] = sort (b(kb));
  wb = wt(kb)(ob);
  rb = zeros (rows (b), 1);
  rb(find (kb)(ob)) = 1:numel (ob);
  cwa = [0; cumsum(wa)];
  cwb = [0; cumsum(wb)];
  oka = [true; diff(as) > 0; true];
  okb = [true; diff(bs) > 0; true];
  thr = chi2inv (0.97, [3, 15]);

  both = find (ka & kb);
  if (isempty (both))
    return;
  endif
  ## A stack of cells, each its position ranges and its observations
  stack = {[1, numel(oa), 1, numel(ob)], both};
  while (! isempty (stack))
    c = stack{end,1};
    in = stack{end,2};
    stack(end,:) = [];
    m = sum (wt(in));
    if (m == 0)
      continue;
    endif
    swa = cwa(c(2)+1) - cwa(c(1));
    swb = cwb(c(4)+1) - cwb(c(3));

    split = false;
    for s = [2, 4]
      ea = stripCuts (c(1), c(2), s, cwa, wa, oka);
      eb = stripCuts (c(3), c(4), s, cwb, wb, okb);
      if (numel (unique (ea)) < 3 || numel (unique (eb)) < 3)
        continue;
      endif
      ia = sum (ra(in) >= ea(2:end-1), 2) + 1;
      ib = sum (rb(in) >= eb(2:end-1), 2) + 1;
      N = accumarray ([ia, ib], wt(in), [s, s]);
      fa = (cwa(ea(2:end)) - cwa(ea(1:end-1))) / swa;
      fb = (cwb(eb(2:end)) - cwb(eb(1:end-1))) / swb;
      E = m * fa * fb';
      k = E > 0;
      if (sum ((N(k) - E(k)) .^ 2 ./ E(k)) > thr(s / 2))
        split = true;
        break;
      endif
    endfor

    ea = unique (stripCuts (c(1), c(2), 2, cwa, wa, oka));
    eb = unique (stripCuts (c(3), c(4), 2, cwb, wb, okb));
    if (split && (numel (ea) > 2 || numel (eb) > 2))
      for i = 1:numel (ea) - 1
        for j = 1:numel (eb) - 1
          sub = in(ra(in) >= ea(i) & ra(in) < ea(i+1)
                   & rb(in) >= eb(j) & rb(in) < eb(j+1));
          stack(end+1,:) = {[ea(i), ea(i+1)-1, eb(j), eb(j+1)-1], sub};
        endfor
      endfor
    else
      I += (m / W) * log (m * W / (swa * swb));
    endif
  endwhile

endfunction

## The s + 1 edges dividing positions lo to hi into s parts of equal weight,
## part i holding positions e(i) to e(i+1) - 1: a position falls below a
## quantile when the middle of its weight does, and an edge where the value
## does not change moves to the nearest one where it does
function e = stripCuts (lo, hi, s, cw, ws, okcut)

  e = [lo, zeros(1, s - 1), hi + 1];
  mid = cw(lo:hi) + ws(lo:hi) / 2 - cw(lo);
  sw = cw(hi+1) - cw(lo);
  for j = 1:s-1
    e(j+1) = lo + sum (mid <= j * sw / s);
    if (! okcut(e(j+1)))
      cand = find (okcut(lo:hi+1)) + lo - 1;
      [~, i] = min (abs (cand - e(j+1)));
      e(j+1) = cand(i);
    endif
  endfor
  e = sort (e);

endfunction

## Test output: a continuous predictor against the class, measured on R2024a
%!shared r40
%! r40 = (1:40)';
%!test  # eight rows that separate the classes show no dependence
%! [idx, s] = fscmrmr ((1:8)', [ones(4, 1); 2 * ones(4, 1)]);
%! assert_equal (idx, 1);
%! assert_equal (s, 0);
%!test  # ten rows do
%! [~, s] = fscmrmr ((1:10)', [ones(5, 1); 2 * ones(5, 1)]);
%! assert_equal (s, log (2), 1e-15);
%!test
%! [~, s] = fscmrmr ((1:100)', [ones(50, 1); 2 * ones(50, 1)]);
%! assert_equal (s, log (2), 1e-15);
%!test  # the first 6 of 40 rows in one class
%! [~, s] = fscmrmr (r40, [ones(6, 1); 2 * ones(34, 1)]);
%! assert_equal (s, 0.3 * log (2), 1e-15);
%!test
%! [~, s] = fscmrmr (r40, [ones(8, 1); 2 * ones(32, 1)]);
%! assert_equal (s, 0.4 * log (2), 1e-15);
%!test
%! [~, s] = fscmrmr (r40, [ones(12, 1); 2 * ones(28, 1)]);
%! assert_equal (s, 0.485763696170346, 1e-14);
%!test
%! [~, s] = fscmrmr (r40, [ones(14, 1); 2 * ones(26, 1)]);
%! assert_equal (s, 0.445986565091178, 1e-14);
%!test
%! [~, s] = fscmrmr (r40, [ones(18, 1); 2 * ones(22, 1)]);
%! assert_equal (s, 0.525597327017864, 1e-14);
%!test  # 20 rows of one class, then 8 of the other
%! [~, s] = fscmrmr ((1:28)', [ones(20, 1); 2 * ones(8, 1)]);
%! assert_equal (s, 0.198042051588556, 1e-14);
%!test
%! [~, s] = fscmrmr ((1:36)', [ones(20, 1); 2 * ones(16, 1)]);
%! assert_equal (s, 0.512545528675807, 1e-14);
%!test  # an increasing transformation changes nothing
%! y = [ones(14, 1); 2 * ones(26, 1)];
%! assert_equal (nthargout (2, @fscmrmr, exp (r40 / 4), y), ...
%!               nthargout (2, @fscmrmr, r40, y));

## Where R2024a scores lower: it does not test on 4 by 4 parts
%!test  # classes in alternating blocks of 10, which R2024a scores 0
%! y = repmat ([ones(10, 1); 2 * ones(10, 1)], 2, 1);
%! [~, s] = fscmrmr (r40, y);
%! assert_equal (s, log (2), 1e-15);
%!test  # 10 of 40 rows separated: the class entropy, where R2024a 0.3466
%! y = [ones(10, 1); 2 * ones(30, 1)];
%! [~, s] = fscmrmr (r40, y);
%! assert_equal (s, -0.25 * log (0.25) - 0.75 * log (0.75), 1e-15);

## Equal values are never parted
%!test  # four values, each in one class, as four categories would score
%! x = repelem ((1:4)', 10);
%! y = repelem ([1; 2; 1; 2], 10);
%! [~, s] = fscmrmr (x, y);
%! assert_equal (s, log (2), 1e-15);
%!test  # a constant predictor
%! [~, s] = fscmrmr (ones (40, 1), [ones(20, 1); 2 * ones(20, 1)]);
%! assert_equal (s, 0);

## Categorical predictors: the plain estimate, measured on R2024a
%!shared A, B, C, D, E, F, y
%! A = [1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2]';
%! B = [1 1 1 1 2 2 2 2 1 1 1 1 2 2 2 2]';
%! D = [1 1 2 2 1 1 2 2 1 1 2 2 1 1 2 2]';
%! E = [1 2 1 2 1 2 1 2 1 2 1 2 1 2 1 2]';
%! y = 1 + (A == 2 | B == 2);
%! C = A;
%! C(D == 2 & E == 2) = 3 - C(D == 2 & E == 2);
%! F = [1 1 1 2 1 1 1 2 1 1 1 2 2 2 2 2]';
%!test
%! [~, s] = fscmrmr (C, y, 'CategoricalPredictors', 1);
%! assert_equal (s, 0.043168444911599, 1e-15);
%!test
%! [~, s] = fscmrmr (A, y, 'CategoricalPredictors', 1);
%! assert_equal (s, 0.215761554338836, 1e-15);
%!test
%! [~, s] = fscmrmr (C, A, 'CategoricalPredictors', 1);
%! assert_equal (s, 0.130812035941137, 1e-15);

## The ranking, measured on R2024a where it follows the six steps
%!test  # the first and a predictor of zero redundancy score their relevance
%! [idx, s] = fscmrmr ([F, A, B], y, 'CategoricalPredictors', 'all');
%! assert_equal (idx, [2, 3, 1]);
%! assert_equal (s(2:3), [0.215761554338836, 0.215761554338836], 1e-15);
%! assert_equal (s(1), 0.024870035701797 / 0.073365015888063, 1e-14);
%!test  # each later predictor scores its relevance over its redundancy
%! [idx, s] = fscmrmr ([A, C, F], y, 'CategoricalPredictors', 'all');
%! assert_equal (idx, [1, 3, 2]);
%! assert_equal (s, [0.215761554338836, ...
%!                   0.043168444911599 / ((0.130812035941137 ...
%!                                         + 0.073365015888063) / 2), ...
%!                   0.024870035701797 / 0.073365015888063], 1e-14);
%!test  # R2024a ranks C last, [2, 3, 5, 4, 1], scoring it 0
%! [idx, s] = fscmrmr ([C, A, B, D, E], y, 'CategoricalPredictors', 'all');
%! assert_equal (idx, [2, 3, 1, 4, 5]);
%! assert_equal (s, [0.043168444911599 / (0.130812035941137 / 2), ...
%!                   0.215761554338836, 0.215761554338836, 0, 0], 1e-14);
%!test  # predictors of zero relevance last, in the order of the columns
%! [idx, s] = fscmrmr ([D, E, A], y, 'CategoricalPredictors', 'all');
%! assert_equal (idx, [3, 1, 2]);
%! assert_equal (s, [0, 0, 0.215761554338836], 1e-15);
%!test  # none relevant
%! [idx, s] = fscmrmr ([D, E], y, 'CategoricalPredictors', 'all');
%! assert_equal (idx, [1, 2]);
%! assert_equal (s, [0, 0]);
%!test  # a single class
%! [idx, s] = fscmrmr ([A, B], ones (16, 1));
%! assert_equal (idx, [1, 2]);
%! assert_equal (s, [0, 0]);

## Two continuous predictors
%!test  # a copy: the diagonal of 16 ranks splits once, ln 2, so MIQ 1
%! x = (1:16)';
%! [idx, s] = fscmrmr ([x, 2 * x], [ones(8, 1); 2 * ones(8, 1)]);
%! assert_equal (idx, [1, 2]);
%! assert_equal (s, [log(2), 1], 1e-15);
%!test  # a continuous and a categorical predictor, as a predictor and class
%! x = (1:16)';
%! [idx, s] = fscmrmr ([x, A], y, 'CategoricalPredictors', 2);
%! s1 = nthargout (2, @fscmrmr, x, y);
%! s2 = nthargout (2, @fscmrmr, x, A);
%! assert_equal (idx, [2, 1]);
%! assert_equal (s, [s1 / s2, 0.215761554338836], 1e-15);

## Weights and the prior
%!test  # integer weights count as repeated observations
%! [~, s] = fscmrmr ([C, A], y, 'CategoricalPredictors', 'all', ...
%!                   'Weights', D);
%! s2 = nthargout (2, @fscmrmr, [C; C(D == 2)], [A; A(D == 2)], ...
%!                 'CategoricalPredictors', 1);
%! s3 = nthargout (2, @fscmrmr, [C; C(D == 2)], [y; y(D == 2)], ...
%!                 'CategoricalPredictors', 1);
%! assert_equal (s(2), 0.215761554338836, 1e-15);
%! assert_equal (s(1), s3 / s2, 1e-14);
%!test  # the uniform prior weights each class alike
%! w = 1 ./ accumarray (y, 1)(y);
%! [~, s] = fscmrmr (C, y, 'CategoricalPredictors', 1, 'Prior', 'uniform');
%! assert_equal (s, nthargout (2, @fscmrmr, C, y, 'CategoricalPredictors', ...
%!                             1, 'Weights', w), 1e-15);
%!test  # a prior as a structure, ordered by name
%! P = struct ('ClassNames', [2; 1], 'ClassProbs', [0.4, 0.6]);
%! [~, s] = fscmrmr (C, y, 'CategoricalPredictors', 1, 'Prior', P);
%! assert_equal (s, nthargout (2, @fscmrmr, C, y, 'CategoricalPredictors', ...
%!                             1, 'Prior', [0.6, 0.4]), 1e-15);

## Missing values
%!test  # each estimate on the observations known for both variables
%! x = (1:40)';
%! x(21:30) = NaN;
%! y40 = [ones(20, 1); 2 * ones(20, 1)];
%! [~, s] = fscmrmr (x, y40);
%! assert_equal (s, nthargout (2, @fscmrmr, x([1:20, 31:40]), ...
%!                             y40([1:20, 31:40])), 1e-15);
%!test  # with UseMissing, the missing values are one more strip
%! x = (1:40)';
%! x(21:30) = NaN;
%! y40 = [ones(20, 1); 2 * ones(20, 1)];
%! y40(31:40) = 1;
%! [~, s] = fscmrmr (x, y40, 'UseMissing', true);
%! assert_equal (s, -0.75 * log (0.75) - 0.25 * log (0.25), 1e-15);
%! assert_equal (nthargout (2, @fscmrmr, x, y40), 0);
%!test  # and of a categorical predictor one more category
%! x = [1; 1; 2; 2; NaN; NaN];
%! yc = [1; 1; 2; 2; 3; 3];
%! [~, s] = fscmrmr (x, yc, 'CategoricalPredictors', 1, 'UseMissing', true);
%! assert_equal (s, log (3), 1e-15);
%! [~, s] = fscmrmr (x, yc, 'CategoricalPredictors', 1);
%! assert_equal (s, log (2), 1e-15);
%!test  # an observation of missing class is left out
%! yc = num2cell (char (96 + y));
%! yc(16) = {''};
%! [~, s] = fscmrmr (A, yc, 'CategoricalPredictors', 1);
%! assert_equal (s, nthargout (2, @fscmrmr, A(1:15), y(1:15), ...
%!                             'CategoricalPredictors', 1), 1e-15);

## The response and the options
%!test  # the type of the labels does not matter
%! s = nthargout (2, @fscmrmr, A, y, 'CategoricalPredictors', 1);
%! yc = num2cell (char (96 + y));
%! assert_equal (nthargout (2, @fscmrmr, A, yc, 'CategoricalPredictors', 1), s);
%! assert_equal (nthargout (2, @fscmrmr, A, categorical (yc), ...
%!                          'CategoricalPredictors', 1), s);
%! assert_equal (nthargout (2, @fscmrmr, A, y == 2, ...
%!                          'CategoricalPredictors', 1), s);
%!test  # a subset of the classes
%! y3 = y;
%! y3(1:2) = 3;
%! [~, s] = fscmrmr (A, y3, 'CategoricalPredictors', 1, 'ClassNames', [1, 2]);
%! assert_equal (s, nthargout (2, @fscmrmr, A(3:end), y3(3:end), ...
%!                             'CategoricalPredictors', 1), 1e-15);
%!test  # categorical predictors as a logical vector
%! [idx, s] = fscmrmr ([F, A, B], y, 'CategoricalPredictors', true (1, 3));
%! assert_equal (idx, [2, 3, 1]);
%!test  # Verbose 0 prints nothing
%! assert_equal (evalc ("fscmrmr (A, y, 'Verbose', 0);"), "");

## A table
%!test  # categorical variables of a table are categorical predictors
%! T = table (categorical (F), categorical (A), categorical (B), y);
%! [idx, s] = fscmrmr (T, 'y');
%! assert_equal (idx, [2, 3, 1]);
%! assert_equal (s(2:3), [0.215761554338836, 0.215761554338836], 1e-15);
%!test  # a formula ranks the predictors it names, in the table's order
%! T = table (categorical (F), categorical (A), categorical (B), y, ...
%!            'VariableNames', {'f', 'a', 'b', 'y'});
%! [idx, s] = fscmrmr (T, 'y ~ b + f');
%! assert_equal (idx, [2, 1]);
%! assert_equal (s(2), 0.215761554338836, 1e-15);
%!test  # weights named in the table are no predictor
%! T = table (categorical (C), categorical (A), 1 + D, y, ...
%!            'VariableNames', {'c', 'a', 'w', 'y'});
%! s = nthargout (2, @fscmrmr, T, 'y', 'Weights', 'w');
%! assert_equal (s, nthargout (2, @fscmrmr, [C, A], y, ...
%!                             'CategoricalPredictors', 'all', ...
%!                             'Weights', 1 + D));

## Test input validation
%!error<Invalid call to fscmrmr> fscmrmr (1)
%!error<fscmrmr: optional arguments must be Name-Value pairs.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Verbose')
%!error<fscmrmr: optional arguments must be Name-Value pairs.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 1, 2)
%!error<fscmrmr: unknown parameter name 'NumBins'.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'NumBins', 10)
%!error<fscmrmr: X must be a nonempty real matrix of type double or single.> ...
%! fscmrmr (int8 ([1; 2]), {'a'; 'b'})
%!error<fscmrmr: X and Y must have the same number of observations.> ...
%! fscmrmr ([1; 2; 3], {'a'; 'b'})
%!error<fscmrmr: 'UseMissing' must be a logical scalar.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'UseMissing', 2)
%!error<fscmrmr: 'Verbose' must be a nonnegative integer.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Verbose', -1)
%!error<fscmrmr: 'Verbose' must be a nonnegative integer.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Verbose', 1.5)
%!error<fscmrmr: 'Weights' must have one value per observation.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Weights', [1; 1; 1])
%!error<fscmrmr: 'Weights' must be nonnegative, finite and not all zero.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Weights', [1; -1])
%!error<fscmrmr: 'Weights' must be nonnegative, finite and not all zero.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Weights', [1; Inf])
%!error<fscmrmr: 'CategoricalPredictors' as a logical vector must have one value per predictor.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'CategoricalPredictors', [true, false])
%!error<fscmrmr: 'CategoricalPredictors' must index the predictors.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'CategoricalPredictors', 2)
%!error<fscmrmr: 'CategoricalPredictors' must be indices, a logical vector or 'all'; naming the predictors needs a table.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'CategoricalPredictors', 'x1')
%!error<fscmrmr: 'Prior' must have one value per class.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Prior', [1, 2, 3])
%!error<fscmrmr: 'Prior' must be nonnegative, finite and not all zero.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Prior', [1, -1])
%!error<fscmrmr: 'Prior' must be 'empirical', 'uniform', a numeric vector or a structure.> ...
%! fscmrmr ([1; 2], {'a'; 'b'}, 'Prior', 'other')
