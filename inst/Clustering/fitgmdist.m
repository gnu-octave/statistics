## Copyright (C) 2015 Lachlan Andrew <lachlanbis@gmail.com>
## Copyright (C) 2018 John Donoghue <john.donoghue@ieee.org>
## Copyright (C) 2022-2023 Andreas Bertsatos <abertsatos@biol.uoa.gr>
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
## @deftypefn  {statistics} {@var{GMdist} =} fitgmdist (@var{data}, @var{k}, @var{param1}, @var{value1}, @dots{})
##
## Fit a Gaussian mixture model with @var{k} components to @var{data}.
## Each row of @var{data} is a data sample.  Each column is a variable.
##
## Optional parameters are:
## @itemize
## @item @qcode{'start'}:  Initialization conditions.  Possible values are:
## @itemize
## @item @qcode{'randSample'} (default) Takes means uniformly from rows of data.
## @item @qcode{'plus'} Use k-means++ to initialize means.
## @item @qcode{'cluster'} Performs an initial clustering with 10% of the data.
## @item @var{vector} A vector whose length is the number of rows in data, and
## whose values are 1 to k specify the components each row is initially
## allocated to.  The mean, variance, and weight of each component is calculated
## from that.
## @item @var{structure} A structure with fields @qcode{mu}, @qcode{Sigma} and
## @qcode{ComponentProportion}.
## @end itemize
## For @qcode{'randSample'}, @qcode{'plus'}, and @qcode{'cluster'}, the initial
## variance of each component is the variance of the entire data sample.
##
## @item @qcode{'Replicates'}: Number of random restarts to perform.
##
## @item @qcode{'RegularizationValue'} or @qcode{'Regularize'}: A small number
## added to the diagonal entries of the covariance to prevent singular
## covariances.
##
## @item @qcode{'SharedCovariance'} or @qcode{'SharedCov'} (logical). True if
## all components must share the same variance, to reduce the number of free
## parameters
##
## @item @qcode{'CovarianceType'} or @qcode{'CovType'} (string). Possible values
## are:
## @itemize
## @item @qcode{'full'} (default) Allow arbitrary covariance matrices.
## @item @qcode{'diagonal'} Force covariances to be diagonal, to reduce the
## number of free parameters.
## @end itemize
##
## @item @qcode{'Options'}: A structure with all of the following fields:
## @itemize
## @item @qcode{MaxIter} Maximum number of EM iterations (default 100).  A
## value of 0 returns the starting point with its likelihood, where MATLAB
## fails.
## @item @qcode{TolFun} Threshold increase in likelihood to terminate EM
## (default 1e-6).
## @item @qcode{Display} Possible values are:
## @itemize
## @item @qcode{'off'} (default): Display nothing.
## @item @qcode{'final'}: Display the total number of iterations and likelihood
## once the execution completes.
## @item @qcode{'iter'}: Display the number of iteration and likelihood after
## each iteration.
## @end itemize
## @end itemize
## @item @qcode{'Weight'}:  A column vector or @math{N*2} matrix. The first
## column consists of non-negative weights given to the samples.  If these are
## all integers, this is equivalent to specifying @qcode{@var{weight}(i)} copies
## of row @qcode{i} of @var{data}, but potentially faster.  If a row of
## @var{data} is used to represent samples that are similar but not identical,
## then the second column of @var{weight} indicates the variance of those
## original samples.  Specifically, in the EM algorithm, the contribution of row
## @qcode{i} towards the variance is set to at least @qcode{@var{weight}(i,2)},
## to prevent spurious components with zero variance.
## @end itemize
##
## @seealso{gmdistribution, kmeans}
## @end deftypefn

function obj = fitgmdist (data, k, varargin)

  if (nargin < 2 || mod (nargin, 2) == 1)
    print_usage;
  endif

  [~, prop] = parseparams (varargin);

  ## defaults for options
  diagonalCovar  = false;      # "full".  (true is "diagonal")
  sharedCovar    = false;
  start          = 'randSample';
  replicates     = 1;
  option.MaxIter = 100;
  option.TolFun  = 1e-6;
  option.Display = 'off';      # "off" (1 is "final", 2 is "iter")
  Regularizer    = 0;
  weights        = [];         # Each row i counts as "weights(i,1)" rows


  ## Remove rows containing NaN / NA
  data = data(! any (isnan (data), 2), :);

  ## Used for getting the number of samples
  nRows = rows (data);
  nCols = columns (data);

  ## Parse options
  while (! isempty (prop))
    try
      switch (lower (prop{1}))
        case {'sharedcovariance', 'sharedcov'}
          sharedCovar = prop{2};
        case {'covariancetype', 'covartype'}
          diagonalCovar  = prop{2};
        case {'regularizationvalue', 'regularize'}
          Regularizer = prop{2};
        case 'replicates'
          replicates = prop{2};
        case 'start'
          start = prop{2};
        case 'weights'
          weights = prop{2};
        case 'options'
          option.MaxIter = prop{2}.MaxIter;
          option.TolFun  = prop{2}.TolFun;
          option.Display = prop{2}.Display;
        otherwise
          error ("fitgmdist: Unknown option %s.", prop{1});
      endswitch
    catch ME
      if (length (prop) < 2)
        error ("fitgmdist: Option '%s' has no argument.", prop{1});
      else
        rethrow (ME)
      endif
    end_try_catch
    prop = prop(3:end);
  endwhile

  ## Process options


  ## Check for the "replicates" property
  try
    if isempty (1:replicates)
      error ("fitgmdist: replicates must be positive.");
    endif
  catch
    error ("fitgmdist: invalid number of replicates.");
  end_try_catch

  ## check for the "option" property
  MaxIter = option.MaxIter;
  TolFun  = option.TolFun;
  switch (lower (option.Display))
    case 'off'
      Display = 0;
    case 'final'
      Display = 1;
    case 'iter'
      Display = 2;
    case 'notify'
      Display = 0;
    otherwise
      error ("fitgmdist: Unknown Display option %s.", option.Display);
  endswitch

  try
    p = ones (1, k) / k;        # Default is uniform component proportions
  catch ME
    if (! isscalar (k) || ! isnumeric (k))
      error ("fitgmdist: The second argument must be a numeric scalar.");
    else
      rethrow (ME)
    endif
  end_try_catch

  ## Check for the "start" property
  if (ischar (start))
    start = lower (start);
    switch (start)
      case {'randsample', 'plus', 'cluster', 'randsamplep', 'plusp', 'clusterp'}
      otherwise
        error ("fitgmdist: Unknown Start value %s\n.", start);
    endswitch
    component_order_free = true;
  else
    component_order_free = false;
    if (! ismatrix (start) || ! isnumeric (start))
      try
        mu    = start.mu;
        Sigma = start.Sigma;
        if (isfield (start, 'ComponentProportion'))
          p = start.ComponentProportion(:)';
        endif
        if (any (size (data, 2) != [size(mu, 2), size(Sigma, 1)]) || ...
            any (k != [size(mu,1), size(p,2)]))
          error ("fitgmdist: Start parameter has mismatched dimensions.");
        endif
      catch
        error ("fitgmdist: invalid start parameter.");
      end_try_catch
    else
      validIndices = 0;
      mu = zeros (k, nRows);
      Sigma = zeros (nRows, nRows, k);
      for i = 1:k
        idx = (start == i);
        validIndices = validIndices + sum (idx);
        mu(i,:) = mean (data(idx,:));
        Sigma(:,:,i) = cov (data(idx,:)) + Regularizer * eye (nCols);
      endfor
      if (validIndices < nRows)
        error (strcat ("fitgmdist: Start is numeric, but is not", ...
                       " integers between 1 and k."));
      endif
    endif
    start = [];                # so that variance isn't recalculated later
    replicates = 1;            # Will be the same each time anyway
  endif

  ## Check for the "SharedCovariance" property
  if (! islogical (sharedCovar))
    error ("fitgmdist: SharedCoveriance must be logical true or false.");
  endif

  ## Check for the "CovarianceType" property
  if (! islogical (diagonalCovar))
    try
      if (strcmpi (diagonalCovar, 'diagonal'))
        diagonalCovar = true;
      elseif (strcmpi (diagonalCovar, 'full'))
        diagonalCovar = false;
      else
        error ("fitgmdist: CovarianceType must be Full or Diagonal.");
      endif
    catch
        error ("fitgmdist: CovarianceType must be 'Full' or 'Diagonal'.");
    end_try_catch
  endif

  ## Check for the "Regularizer" property
  try
    if (Regularizer < 0)
      error ("fitgmdist: Regularizer must be non-negative");
    endif
  catch ME
    if (! isscalar (Regularizer) || ! isnumeric (Regularizer))
      error ("fitgmdist: Regularizer must be a numeric scalar");
    else
      rethrow (ME)
    endif
  end_try_catch

  ## Check for the "Weights" property and the matrix
  try
    if (! isempty (weights))
      if (columns (weights) > 2 || any (weights(:) < 0))
        error (strcat ("fitgmdist: weights must be a nonnegative", ...
                       " numeric dx1 or dx2 matrix."));
      endif
      if (rows (weights) != nRows)
        error (strcat ("fitgmdist: number of weights %d must match", ...
                       " number of samples %d."), rows (weights), nRows);
      endif
      non_zero = (weights(:,1) > 0);
      weights = weights(non_zero,:);
      data    = data(non_zero,:);

      nRows = rows (data);
      raw_samples = sum (weights(:,1));
    else
      raw_samples = nRows;
    endif

    ## Validate the matrix
    if (! isreal (data(k,1)))
      error ("fitgmdist: first input argument must be a DxN real data matrix.");
    endif
  catch ME
    if (! isnumeric (data) || ! ismatrix (data) || ! isreal (data))
      error ("fitgmdist: first input argument must be a DxN real data matrix.");
    elseif (k > nRows || k < 0)
      if (exists ('non_zero', 'var') && k <= length (non_zero))
        error (strcat ("fitgmdist: The number of non-zero weights (%d)", ...
                       " must be at least the number of components", ...
                       " (%d)."), nRows, k);
      else
        error (strcat ("fitgmdist: The number of components (%d) must be", ...
                       " a positive number less than the number of data", ...
                       " rows (%d)."), k, nRows);
      endif
    elseif (! ismatrix (weights) || ! isnumeric (weights))
      error (strcat ("fitgmdist: weights must be a nonnegative numeric", ...
                     " dx1 or dx2 matrix."));
    else
      rethrow (ME)
    endif
  end_try_catch


  ## Done processing options
  #######################################

  ## #sed to hold the probability of each class, given each data vector
  try
    p_x_l = zeros (nRows, k);  # probability of observation x given class l

    best = -realmax;
    best_params = [];
    diag_slice = 1:(nCols+1):(nCols)^2;

    ## Create index slices to calculate symmetric
    ## completion of upper triangular Mx
    lower_half = zeros (nCols * (nCols - 1) / 2, 1);
    upper_half = zeros (nCols * (nCols - 1) / 2, 1);
    i = 1;
    for rw = 1:nCols
      for cl = rw+1:nCols
        upper_half(i) = sub2ind ([nCols, nCols], rw, cl);
        lower_half(i) = sub2ind ([nCols, nCols], cl, rw);
        i = i + 1;
      endfor
    endfor

    for rep = 1:replicates
      if (! isempty (start))
        ## Initialize the means
        switch (start)
          case {'randsample'}
            if (isempty (weights))
              idx = randperm (nRows, k);
            else
              idx = randsample (nRows, k, false, weights);
            endif
            mu = data(idx, :);
          case {'plus'}           # k-means++, by Arthur and Vassilios
            mu(1,:) = data(randi (nRows),:);
            d = inf (nRows, 1);   # Distance to nearest centroid so far
            for i = 2:k
              d = min (d, sum (bsxfun (@minus, data, mu(i-1, :)).^2, 2));
                      # pick next sample with prob. prop to dist.*weights
              if (isempty (weights))
                cs = cumsum (d);
              else
                cs = cumsum (d .* weights(:,1));
              endif
              mu(i,:) = data(find (cs > rand * cs(end), 1), :);
            endfor
          case {'cluster'}
            subsamp = max (k, ceil (nRows/10));
            if (isempty (weights))
              idx = randperm (nRows, subsamp);
            else
              idx = randsample (nRows, subsamp, false, weights);
            endif
            [~, mu] = kmeans (data(idx), k, 'start', 'sample');
        endswitch

        ## Initialize the variance, unless set explicitly
        Sigma = var (data) + Regularizer;
        if (! diagonalCovar)
          Sigma = diag (Sigma);
        endif
        if (! sharedCovar)
          Sigma = repmat (Sigma, [1, 1, k]);
        endif
      endif

      ## Run the algorithm
      iter = 1;

      log_likeli = -inf;
      incr = 1;

      while (incr > TolFun && iter <= MaxIter)
        iter = iter + 1;
        ## The parameters this step's log-likelihood belongs to
        prev_mu = mu;
        prev_Sigma = Sigma;
        prev_p = p;
        #######################################
        ## "E step"
        ## Calculate probability of class  l  given observations
        for i = 1:k
          if (sharedCovar)
            sig = Sigma;
          else
            sig = Sigma(:,:,i);
          endif
          if (diagonalCovar)
            sig = diag (sig);
          endif
          try
            p_x_l(:, i) = mvnpdf (data, mu(i, :), sig);
          catch ME
            if (strfind (ME.message, 'positive definite'))
              error (strcat ("fitgmdist: Covariance is not positive", ...
                             " definite.  Increase RegularizationValue."));
            else
              rethrow (ME)
            endif
          end_try_catch
        endfor
        ## Bayes' rule
        p_x_l = bsxfun (@times, p_x_l, p);                # weight by priors
        p_l_x = bsxfun (@rdivide, p_x_l, sum (p_x_l, 2)); # Normalize

        #######################################
        ## "M step"
        ## Calculate new parameters
        if (! isempty (weights))
          p_l_x = bsxfun (@times, p_l_x, weights(:,1));
        endif

        sum_p_l_x = sum (p_l_x);   # row vec of \sum_{data} p(class|data,params)

        p  = sum_p_l_x / raw_samples;                       # new proportions
        mu = bsxfun (@rdivide, p_l_x' * data, sum_p_l_x');  # new means
        if (sharedCovar)
          sumSigma = zeros (size (Sigma(:,:,1))); # diagonalCovar gives size
        endif
        for i = 1:k
          ## Sigma
          deviation = bsxfun (@minus, data, mu(i,:));
          lhs = bsxfun (@times, p_l_x(:,i), deviation);

          ## Calculate covariance
          ## Iterate either over elements of the covariance matrix,
          ## since there should be fewer of those than rows of data.
          for rw = 1:nCols
            for cl = rw:nCols
              sig(rw,cl) = lhs(:,rw)' * deviation(:,cl);
            endfor
          endfor
          sig(lower_half) = sig(upper_half);

          sig = sig/sum_p_l_x(i) + Regularizer*eye (nCols);

          if (columns (weights) > 1)   # don't give "singleton" clusters low var
            sig(diag_slice) = max (sig(diag_slice), weights(i,2));
          endif

          if (diagonalCovar)
            sig = diag (sig)';
          endif

          if (sharedCovar)
            sumSigma = sumSigma + sig * p(i);         # Heuristic. Should it use
          else                                        # old p?  Something else?
            Sigma(:,:,i) = sig;
          endif
        endfor
        if (sharedCovar)
          Sigma = sumSigma;
        endif
        #######################################

        ## Calculate the new (and relative change in) log-likelihood
        if (isempty (weights))
          new_log_likeli = sum (log (sum (p_x_l, 2)));
        else
          new_log_likeli = sum (weights(:,1) .* log (sum (p_x_l, 2)));
        endif
        incr  = (new_log_likeli - log_likeli)/max (1,abs (new_log_likeli));
        if (Display == 2)
          fprintf ("iter %d  log-likelihood %g\n", iter-1, new_log_likeli);
        endif
        log_likeli = new_log_likeli;
      endwhile
      ## Converged, return the parameters of the last log-likelihood, as
      ## MATLAB does; stopped by MaxIter, the last update
      if (iter > 1 && incr <= TolFun)
        mu = prev_mu;
        Sigma = prev_Sigma;
        p = prev_p;
      endif
      ## With no EM step run, the log-likelihood of the starting point
      if (iter == 1)
        lik = pdf (gmdistribution (mu, Sigma, p'), data);
        if (isempty (weights))
          log_likeli = sum (log (lik));
        else
          log_likeli = sum (weights(:,1) .* log (lik));
        endif
      endif
      if (log_likeli > best)
        best = log_likeli;
        best_params.mu    = mu;
        best_params.Sigma = Sigma;
        best_params.p     = p;
      endif
    endfor
  catch ME
    try
      if (1 < MaxIter), endif
    catch
      error ("fitgmdist: invalid MaxIter.");
    end_try_catch
    rethrow (ME)
  end_try_catch

  ## List components in descending order of proportion,
  ## unless the order was implicitly specified by "start"
  if (component_order_free)
    [~, idx] = sort (-best_params.p);
    best_params.p  = best_params.p (idx);
    best_params.mu = best_params.mu(idx,:);
    if (! sharedCovar)
      best_params.Sigma = best_params.Sigma(:,:,idx);
    endif
  endif

  ## Calculate number of parameters
  if (diagonalCovar)
    params = nCols;
  else
    params = nCols * (nCols+1) / 2;
  endif
  params = params*size (Sigma, 3) + numel (mu) + rows (mu) - 1;

  ## This works in Octave, but not in Matlab
  #obj = gmdistribution (best_params.mu, best_params.Sigma, best_params.p', extra);
  obj = gmdistribution (best_params.mu, best_params.Sigma, best_params.p');

  obj.NegativeLogLikelihood = -best;
  obj.AIC = -2*(best - params);
  obj.BIC = -2*best + params * log (raw_samples);
  obj.Converged = (incr <= TolFun);
  obj.NumIterations = iter-1;
  obj.RegularizationValue = Regularizer;

  if (Display == 1)
    fprintf ("  %d iterations   log-likelihood = %g\n", ...
              obj.NumIterations, -obj.NegativeLogLikelihood);
  endif
endfunction

%!demo
%! ## Generate a two-cluster problem
%! rng (42);
%! C1 = randn (100, 2) + 2;
%! C2 = randn (100, 2) - 2;
%! data = [C1; C2];
%!
%! ## Perform clustering
%! GMModel = fitgmdist (data, 2);
%!
%! ## Plot the result
%! figure
%! [heights, bins] = hist3 ([C1; C2]);
%! [xx, yy] = meshgrid (bins{1}, bins{2});
%! bbins = [xx(:), yy(:)];
%! contour (reshape (GMModel.pdf (bbins), size (heights)));

%!demo
%! rng (42);
%! Angle_Theta = [ 30 + 10 * randn(1, 10),  60 + 10 * randn(1, 10) ]';
%! nbOrientations = 2;
%! initial_orientations = [38.0; 18.0];
%! initial_weights = ones (1, nbOrientations) / nbOrientations;
%! initial_Sigma = 10 * ones (1, 1, nbOrientations);
%! start = struct ('mu', initial_orientations, 'Sigma', initial_Sigma, ...
%!                 'ComponentProportion', initial_weights);
%! GMModel_Theta = fitgmdist (Angle_Theta, nbOrientations, 'Start', start , ...
%!                            'RegularizationValue', 0.0001)

## Test results against MATLAB example
%!test
%! load fisheriris
%! classes = unique (species);
%! [~, score] = pca (meas, 'NumComponents', 2);
%! options.MaxIter = 1000;
%! options.TolFun = 1e-6;
%! options.Display = 'off';
%! GMModel = fitgmdist (score, 2, 'Options', options);
%! assert_equal (isa (GMModel, 'gmdistribution'), true);
%! assert_equal (GMModel.mu, [1.3212, -0.0954; -2.6424, 0.1909], 1e-4);

## No EM step returns the starting point with its likelihood
%!test
%! load fisheriris
%! X = meas(:,1:2);
%! S = struct ('mu', X([1, 51],:), 'Sigma', cat (3, eye (2), eye (2)), ...
%!             'ComponentProportion', [0.5, 0.5]);
%! options = struct ('MaxIter', 0, 'TolFun', 1e-6, 'Display', 'off');
%! G = fitgmdist (X, 2, 'Start', S, 'Options', options);
%! assert_equal (G.mu, S.mu);
%! assert_equal (G.NumIterations, 0);
%! assert_equal (G.Converged, false);
%! nll = -sum (log (pdf (gmdistribution (S.mu, S.Sigma, [0.5, 0.5]), X)));
%! assert_equal (G.NegativeLogLikelihood, nll, 1e-10);

## Values checked against MATLAB R2024a.  Converged, the parameters are those
## of the reported likelihood; stopped by MaxIter, those of the last update.
%!test
%! load fisheriris
%! X = meas(:,1:2);
%! S = struct ('mu', X([1, 51],:), 'Sigma', cat (3, eye (2), eye (2)), ...
%!             'ComponentProportion', [0.5, 0.5]);
%! options = struct ('MaxIter', 100, 'TolFun', 1e-6, 'Display', 'off');
%! G = fitgmdist (X, 2, 'Start', S, 'Options', options);
%! assert_equal (G.NumIterations, 20);
%! assert_equal (G.mu, [5.0163712005056782, 3.4547434334001554; ...
%!                      6.2366722729173318, 2.8683079098768118], 1e-8);
%! assert_equal (G.NegativeLogLikelihood, 225.91571677229396, 1e-8);
%! assert_equal (-sum (log (pdf (G, X))), G.NegativeLogLikelihood, 1e-10);
%!test
%! load fisheriris
%! X = meas(:,1:2);
%! S = struct ('mu', X([1, 51],:), 'Sigma', cat (3, eye (2), eye (2)), ...
%!             'ComponentProportion', [0.5, 0.5]);
%! options = struct ('MaxIter', 5, 'TolFun', 1e-6, 'Display', 'off');
%! G = fitgmdist (X, 2, 'Start', S, 'Options', options);
%! assert_equal (G.mu, [5.2685393078279175, 3.1752930402569604; ...
%!                      6.4612669859457217, 2.9305204763341486], 1e-10);
%! assert_equal (G.NegativeLogLikelihood, 250.92335726435553, 1e-10);

## AIC and BIC count every element of the means
%!test
%! load fisheriris
%! options = struct ('MaxIter', 100, 'TolFun', 1e-6, 'Display', 'off');
%! G = fitgmdist (meas, 1, 'Options', options);
%! nll = G.NegativeLogLikelihood;
%! assert_equal (G.AIC, 2 * nll + 2 * 14, 1e-10);
%! assert_equal (G.BIC, 2 * nll + 14 * log (150), 1e-10);
%! S = struct ('mu', meas([1, 51, 101],:), 'Sigma', diag (var (meas)));
%! G = fitgmdist (meas, 3, 'Start', S, 'SharedCovariance', true, ...
%!                'Options', options);
%! nll = G.NegativeLogLikelihood;
%! assert_equal (G.AIC, 2 * nll + 2 * 24, 1e-10);
%! assert_equal (G.BIC, 2 * nll + 24 * log (150), 1e-10);

