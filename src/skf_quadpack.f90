!> Adaptive quadrature: the QUADPACK routines dqagse, dqagie and dqagpe used by
!> scipy.integrate.quad (finite interval, infinite interval and interval with break points).
!> Copied from Jacob Williams' modern QUADPACK (https://github.com/jacobwilliams/quadpack,
!> BSD-3-Clause, Copyright (c) 2021-2022 Jacob Williams; the original QUADPACK is a public
!> domain SLATEC work), with the integrand passed as a class(scalar_function) object.
!> See LICENSES/ for the license text.
module skf_quadpack
use skf_kinds, only: dp
use skf_optimize, only: scalar_function
implicit none
private
public :: quad, dqagse, dqagie, dqagpe

real(dp), parameter :: uflow = tiny(1.0_dp)
real(dp), parameter :: oflow = huge(1.0_dp)
real(dp), parameter :: epmach = epsilon(1.0_dp)
integer, parameter :: limexp = 50

contains

   subroutine dqagie(f, Bound, Inf, Epsabs, Epsrel, Limit, Result, Abserr, &
                 Neval, Ier, Alist, Blist, Rlist, Elist, Iord, Last)
      implicit none

      class(scalar_function), intent(inout) :: f
      ! function subprogram defining the integrand function `f%eval(x)`.
      integer, intent(in) :: Limit !! gives an upper bound on the number of subintervals
                            !! in the partition of `(a,b)`, `limit>=1`
      real(dp), intent(out) :: Abserr !! estimate of the modulus of the absolute error,
                              !! which should equal or exceed `abs(i-result)`
      real(dp), intent(out) :: Alist(Limit) !! vector of dimension at least `limit`, the first
                                   !! `last` elements of which are the left
                                   !! end points of the subintervals in the partition
                                   !! of the transformed integration range (0,1).
      real(dp), intent(out) :: Blist(Limit) !! vector of dimension at least `limit`, the first
                                   !! `last` elements of which are the right
                                   !! end points of the subintervals in the partition
                                   !! of the transformed integration range (0,1).
      real(dp), intent(out) :: Elist(Limit) !! vector of dimension at least `limit`,  the first
                                   !! `last` elements of which are the moduli of the
                                   !! absolute error estimates on the subintervals
      real(dp), intent(out) :: Rlist(Limit) !! vector of dimension at least `limit`, the first
                                   !! `last` elements of which are the integral
                                   !! approximations on the subintervals
      real(dp), intent(in) :: Epsabs !! absolute accuracy requested
      real(dp), intent(in) :: Epsrel !! relative accuracy requested
                              !! if `epsabs<=0`
                              !! and `epsrel<max(50*rel.mach.acc.,0.5e-28)`,
                              !! the routine will end with `ier = 6`.
      real(dp), intent(out) :: Result !! approximation to the integral
      real(dp), intent(in) :: Bound !! finite bound of integration range
                             !! (has no meaning if interval is doubly-infinite)
      integer, intent(out) :: Ier !! * ier = 0 normal and reliable termination of the
                           !!   routine. it is assumed that the requested
                           !!   accuracy has been achieved.
                           !! * ier>0 abnormal termination of the routine. the
                           !!   estimates for result and error are less
                           !!   reliable. it is assumed that the requested
                           !!   accuracy has not been achieved.
                           !!
                           !! error messages:
                           !!
                           !! * ier = 1 maximum number of subdivisions allowed
                           !!   has been achieved. one can allow more
                           !!   subdivisions by increasing the value of
                           !!   limit (and taking the according dimension
                           !!   adjustments into account). however,if
                           !!   this yields no improvement it is advised
                           !!   to analyze the integrand in order to
                           !!   determine the integration difficulties.
                           !!   if the position of a local difficulty can
                           !!   be determined (e.g. singularity,
                           !!   discontinuity within the interval) one
                           !!   will probably gain from splitting up the
                           !!   interval at this point and calling the
                           !!   integrator on the subranges. if possible,
                           !!   an appropriate special-purpose integrator
                           !!   should be used, which is designed for
                           !!   handling the type of difficulty involved.
                           !! * ier = 2 the occurrence of roundoff error is
                           !!   detected, which prevents the requested
                           !!   tolerance from being achieved.
                           !!   the error may be under-estimated.
                           !! * ier = 3 extremely bad integrand behaviour occurs
                           !!   at some points of the integration
                           !!   interval.
                           !! * ier = 4 the algorithm does not converge.
                           !!   roundoff error is detected in the
                           !!   extrapolation table.
                           !!   it is assumed that the requested tolerance
                           !!   cannot be achieved, and that the returned
                           !!   result is the best which can be obtained.
                           !! * ier = 5 the integral is probably divergent, or
                           !!   slowly convergent. it must be noted that
                           !!   divergence can occur with any other value
                           !!   of ier.
                           !! * ier = 6 the input is invalid, because
                           !!   `(epsabs<=0 and epsrel<max(50*rel.mach.acc.,0.5e-28)`,
                           !!   `result`, `abserr`, `neval`, `last`, `rlist(1)`,
                           !!   `elist(1)` and `iord(1)` are set to zero.
                           !!   `alist(1)` and `blist(1)` are set to 0
                           !!   and 1 respectively.
      integer, intent(in) :: Inf !! indicating the kind of integration range involved
                           !! * inf = 1  corresponds to `(bound,+infinity)`
                           !! * inf = -1 corresponds to `(-infinity,bound)`
                           !! * inf = 2  corresponds to `(-infinity,+infinity)`
      integer, intent(out) :: Iord(Limit) !! vector of dimension `limit`, the first `k`
                                 !! elements of which are pointers to the
                                 !! error estimates over the subintervals,
                                 !! such that `elist(iord(1)), ..., elist(iord(k))`
                                 !! form a decreasing sequence, with `k = last`
                                 !! if `last<=(limit/2+2)`, and `k = limit+1-last`
                                 !! otherwise
      integer, intent(out) :: Last !! number of subintervals actually produced
                            !! in the subdivision process
      integer, intent(out) :: Neval !! number of integrand evaluations

      real(dp) :: area1, a1, b1, defab1, error1 !! variable for the left subinterval
      real(dp) :: area2, a2, b2, defab2, error2 !! variable for the right subinterval
      real(dp) :: area12 !! `area1 + area2`
      real(dp) :: erro12 !! `error1 + error2`
      real(dp) :: errmax !! `elist(maxerr)`
      real(dp) :: erlast !! error on the interval currently subdivided
                     !! (before that subdivision has taken place)
      real(dp) :: area !! sum of the integrals over the subintervals
      real(dp) :: errsum !! sum of the errors over the subintervals
      real(dp) :: errbnd !! requested accuracy `max(epsabs,epsrel*abs(result))`
      real(dp) :: small !! length of the smallest interval considered up
                    !! to now, multiplied by 1.5
      real(dp) :: erlarg !! sum of the errors over the intervals larger
                     !! than the smallest interval considered up to now
      integer :: maxerr !! pointer to the interval with largest error estimate
      integer :: nres !! number of calls to the extrapolation routine
      integer :: numrl2 !! number of elements currently in rlist2. if an
                    !! appropriate approximation to the compounded
                    !! integral has been obtained, it is put in
                    !! rlist2(numrl2) after numrl2 has been increased
                    !! by one.
      logical :: extrap !! logical variable denoting that the routine
                    !! is attempting to perform extrapolation. i.e.
                    !! before subdividing the smallest interval we
                    !! try to decrease the value of erlarg.
      logical :: noext !! logical variable denoting that extrapolation
                   !! is no longer allowed (true-value)
      real(dp) :: rlist2(limexp + 2) !! array of dimension at least (`limexp+2`),
                              !! containing the part of the epsilon table
                              !! which is still needed for further computations.
      real(dp) :: abseps, boun, correc, defabs, dres, &
               ertest, resabs, reseps, res3la(3)
      integer :: id, ierro, iroff1, iroff2, iroff3, &
               jupbnd, k, ksgn, ktmin, nrmax

      ! test on validity of parameters

      Ier = 0
      Neval = 0
      Last = 0
      Result = 0.0_dp
      Abserr = 0.0_dp
      Alist(1) = 0.0_dp
      Blist(1) = 1.0_dp
      Rlist(1) = 0.0_dp
      Elist(1) = 0.0_dp
      Iord(1) = 0
      if (Epsabs <= 0.0_dp .and. Epsrel < max(50.0_dp*epmach, 0.5e-28_dp)) &
         Ier = 6
      if (Ier == 6) return

      main : block

         ! first approximation to the integral

         ! determine the interval to be mapped onto (0,1).
         ! if inf = 2 the integral is computed as i = i1+i2, where
         ! i1 = integral of f over (-infinity,0),
         ! i2 = integral of f over (0,+infinity).

         boun = Bound
         if (Inf == 2) boun = 0.0_dp
         call dqk15i(f, boun, Inf, 0.0_dp, 1.0_dp, Result, Abserr, defabs, &
                  resabs)

         ! test on accuracy

         Last = 1
         Rlist(1) = Result
         Elist(1) = Abserr
         Iord(1) = 1
         dres = abs(Result)
         errbnd = max(Epsabs, Epsrel*dres)
         if (Abserr <= 100.0_dp*epmach*defabs .and. Abserr > errbnd) Ier = 2
         if (Limit == 1) Ier = 1
         if (Ier /= 0 .or. (Abserr <= errbnd .and. Abserr /= resabs) .or. &
            Abserr == 0.0_dp) exit main

         ! initialization

         rlist2(1) = Result
         errmax = Abserr
         maxerr = 1
         area = Result
         errsum = Abserr
         Abserr = oflow
         nrmax = 1
         nres = 0
         ktmin = 0
         numrl2 = 2
         extrap = .false.
         noext = .false.
         ierro = 0
         iroff1 = 0
         iroff2 = 0
         iroff3 = 0
         ksgn = -1
         if (dres >= (1.0_dp - 50.0_dp*epmach)*defabs) ksgn = 1

         ! main do-loop

         loop: do Last = 2, Limit

            ! bisect the subinterval with nrmax-th largest error estimate.

            a1 = Alist(maxerr)
            b1 = 0.5_dp*(Alist(maxerr) + Blist(maxerr))
            a2 = b1
            b2 = Blist(maxerr)
            erlast = errmax
            call dqk15i(f, boun, Inf, a1, b1, area1, error1, resabs, defab1)
            call dqk15i(f, boun, Inf, a2, b2, area2, error2, resabs, defab2)

            ! improve previous approximations to integral
            ! and error and test for accuracy.

            area12 = area1 + area2
            erro12 = error1 + error2
            errsum = errsum + erro12 - errmax
            area = area + area12 - Rlist(maxerr)
            if (defab1 /= error1 .and. defab2 /= error2) then
               if (abs(Rlist(maxerr) - area12) <= 0.1e-4_dp*abs(area12) .and. &
                  erro12 >= 0.99_dp*errmax) then
                  if (extrap) iroff2 = iroff2 + 1
                  if (.not. extrap) iroff1 = iroff1 + 1
               end if
               if (Last > 10 .and. erro12 > errmax) iroff3 = iroff3 + 1
            end if
            Rlist(maxerr) = area1
            Rlist(Last) = area2
            errbnd = max(Epsabs, Epsrel*abs(area))

            ! test for roundoff error and eventually set error flag.

            if (iroff1 + iroff2 >= 10 .or. iroff3 >= 20) Ier = 2
            if (iroff2 >= 5) ierro = 3

            ! set error flag in the case that the number of
            ! subintervals equals limit.

            if (Last == Limit) Ier = 1

            ! set error flag in the case of bad integrand behaviour
            ! at some points of the integration range.

            if (max(abs(a1), abs(b2)) <= (1.0_dp + 100.0_dp*epmach) &
               *(abs(a2) + 1000.0_dp*uflow)) Ier = 4

            ! append the newly-created intervals to the list.

            if (error2 > error1) then
               Alist(maxerr) = a2
               Alist(Last) = a1
               Blist(Last) = b1
               Rlist(maxerr) = area2
               Rlist(Last) = area1
               Elist(maxerr) = error2
               Elist(Last) = error1
            else
               Alist(Last) = a2
               Blist(maxerr) = b1
               Blist(Last) = b2
               Elist(maxerr) = error1
               Elist(Last) = error2
            end if

            ! call subroutine dqpsrt to maintain the descending ordering
            ! in the list of error estimates and select the subinterval
            ! with nrmax-th largest error estimate (to be bisected next).

            call dqpsrt(Limit, Last, maxerr, errmax, Elist, Iord, nrmax)
            if (errsum <= errbnd) then
               ! compute global integral sum.
               Result = sum(Rlist(1:Last))
               Abserr = errsum
               exit main
            end if
            if (Ier /= 0) exit
            if (Last == 2) then
               small = 0.375_dp
               erlarg = errsum
               ertest = errbnd
               rlist2(2) = area
            elseif (.not. (noext)) then
               erlarg = erlarg - erlast
               if (abs(b1 - a1) > small) erlarg = erlarg + erro12
               if (.not. (extrap)) then
                  ! test whether the interval to be bisected next is the
                  ! smallest interval.
                  if (abs(Blist(maxerr) - Alist(maxerr)) > small) cycle loop
                  extrap = .true.
                  nrmax = 2
               end if
               if (ierro /= 3 .and. erlarg > ertest) then

                  ! the smallest interval has the largest error.
                  ! before bisecting decrease the sum of the errors over the
                  ! larger intervals (erlarg) and perform extrapolation.

                  id = nrmax
                  jupbnd = Last
                  if (Last > (2 + Limit/2)) jupbnd = Limit + 3 - Last
                  do k = id, jupbnd
                     maxerr = Iord(nrmax)
                     errmax = Elist(maxerr)
                     if (abs(Blist(maxerr) - Alist(maxerr)) > small) cycle loop
                     nrmax = nrmax + 1
                  end do
               end if

               ! perform extrapolation.

               numrl2 = numrl2 + 1
               rlist2(numrl2) = area
               call dqelg(numrl2, rlist2, reseps, abseps, res3la, nres)
               ktmin = ktmin + 1
               if (ktmin > 5 .and. Abserr < 0.1e-02_dp*errsum) Ier = 5
               if (abseps < Abserr) then
                  ktmin = 0
                  Abserr = abseps
                  Result = reseps
                  correc = erlarg
                  ertest = max(Epsabs, Epsrel*abs(reseps))
                  if (Abserr <= ertest) exit
               end if

               ! prepare bisection of the smallest interval.

               if (numrl2 == 1) noext = .true.
               if (Ier == 5) exit
               maxerr = Iord(1)
               errmax = Elist(maxerr)
               nrmax = 1
               extrap = .false.
               small = small*0.5_dp
               erlarg = errsum
            end if

         end do loop

         ! set final result and error estimate.

         if (Abserr /= oflow) then
            if ((Ier + ierro) /= 0) then
               if (ierro == 3) Abserr = Abserr + correc
               if (Ier == 0) Ier = 3
               if (Result == 0.0_dp .or. area == 0.0_dp) then
                  if (Abserr > errsum) then
                     ! compute global integral sum.
                     Result = sum(Rlist(1:Last))
                     Abserr = errsum
                     exit main
                  end if
                  if (area == 0.0_dp) exit main
               elseif (Abserr/abs(Result) > errsum/abs(area)) then
                  ! compute global integral sum.
                  Result = sum(Rlist(1:Last))
                  Abserr = errsum
                  exit main
               end if
            end if

            ! test on divergence

            if (ksgn /= (-1) .or. max(abs(Result), abs(area)) > defabs*0.01_dp) then
               if (0.01_dp > (Result/area) .or. &
                  (Result/area) > 100.0_dp .or. &
                  errsum > abs(area)) Ier = 6
            end if

         else
            ! compute global integral sum.
            Result = sum(Rlist(1:Last))
            Abserr = errsum
         end if

      end block main

      Neval = 30*Last - 15
      if (Inf == 2) Neval = 2*Neval
      if (Ier > 2) Ier = Ier - 1

   end subroutine dqagie

   subroutine dqagpe(f, a, b, Npts2, Points, Epsabs, Epsrel, Limit, Result, &
                 Abserr, Neval, Ier, Alist, Blist, Rlist, Elist, Pts, &
                 Iord, Level, Ndin, Last)
      implicit none

      class(scalar_function), intent(inout) :: f
      real(dp), intent(out) :: Abserr !! estimate of the modulus of the absolute error,
                              !! which should equal or exceed `abs(i-result)`
      real(dp), intent(out) :: Alist(Limit) !! vector of dimension at least `limit`, the first
                                   !! `last` elements of which are the left end points
                                   !! of the subintervals in the partition of the given
                                   !! integration range (a,b)
      real(dp), intent(out)  :: Blist(Limit) !! vector of dimension at least `limit`, the first
                                    !! `last` elements of which are the right end points
                                    !! of the subintervals in the partition of the given
                                    !! integration range (a,b)
      real(dp), intent(out)  :: Elist(Limit) !! vector of dimension at least `limit`, the first
                                    !! `last` elements of which are the moduli of the
                                    !! absolute error estimates on the subintervals
      real(dp), intent(out)  :: Rlist(Limit) !! vector of dimension at least `limit`, the first
                                    !! `last` elements of which are the integral
                                    !! approximations on the subintervals
      real(dp), intent(in) :: Epsabs !! absolute accuracy requested
      real(dp), intent(in) :: Epsrel !! relative accuracy requested
                              !! if  `epsabs<=0`
                              !! and `epsrel<max(50*rel.mach.acc.,0.5e-28)`,
                              !! the routine will end with ier = 6.
      real(dp), intent(in) :: Points(Npts2) !! vector of dimension npts2, the first (npts2-2)
                                   !! elements of which are the user provided break
                                   !! points. if these points do not constitute an
                                   !! ascending sequence there will be an automatic
                                   !! sorting.
      real(dp), intent(out) :: Pts(Npts2) !! vector of dimension at least npts2, containing the
                                 !! integration limits and the break points of the
                                 !! interval in ascending sequence.
      integer, intent(out) :: Ier !! * ier = 0 normal and reliable termination of the
                           !!   routine. it is assumed that the requested
                           !!   accuracy has been achieved.
                           !! * ier>0 abnormal termination of the routine.
                           !!   the estimates for integral and error are
                           !!   less reliable. it is assumed that the
                           !!   requested accuracy has not been achieved.
                           !!
                           !! error messages:
                           !!
                           !! * ier = 1 maximum number of subdivisions allowed
                           !!   has been achieved. one can allow more
                           !!   subdivisions by increasing the value of
                           !!   limit (and taking the according dimension
                           !!   adjustments into account). however, if
                           !!   this yields no improvement it is advised
                           !!   to analyze the integrand in order to
                           !!   determine the integration difficulties. if
                           !!   the position of a local difficulty can be
                           !!   determined (i.e. singularity,
                           !!   discontinuity within the interval), it
                           !!   should be supplied to the routine as an
                           !!   element of the vector points. if necessary
                           !!   an appropriate special-purpose integrator
                           !!   must be used, which is designed for
                           !!   handling the type of difficulty involved.
                           !! * ier = 2 the occurrence of roundoff error is
                           !!   detected, which prevents the requested
                           !!   tolerance from being achieved.
                           !!   the error may be under-estimated.
                           !! * ier = 3 extremely bad integrand behaviour occurs
                           !!   at some points of the integration
                           !!   interval.
                           !! * ier = 4 the algorithm does not converge.
                           !!   roundoff error is detected in the
                           !!   extrapolation table. it is presumed that
                           !!   the requested tolerance cannot be
                           !!   achieved, and that the returned result is
                           !!   the best which can be obtained.
                           !! * ier = 5 the integral is probably divergent, or
                           !!   slowly convergent. it must be noted that
                           !!   divergence can occur with any other value
                           !!   of ier>0.
                           !! * ier = 6 the input is invalid because
                           !!   `npts2<2` or
                           !!   break points are specified outside
                           !!   the integration range or
                           !!   `(epsabs<=0 and epsrel<max(50*rel.mach.acc.,0.5e-28))`
                           !!   or `limit<npts2`.
                           !!   `result`, `abserr`, `neval`, `last`, `rlist(1)`,
                           !!   and elist(1) are set to zero. alist(1) and
                           !!   blist(1) are set to `a` and `b` respectively.
      integer, intent(out) :: Iord(Limit) !! vector of dimension at least `limit`, the first `k`
                                 !! elements of which are pointers to the
                                 !! error estimates over the subintervals,
                                 !! such that `elist(iord(1)), ..., elist(iord(k))`
                                 !! form a decreasing sequence, with `k = last`
                                 !! if `last<=(limit/2+2)`, and `k = limit+1-last`
                                 !! otherwise
      integer, intent(out) :: Last !! number of subintervals actually produced in the
                            !! subdivisions process
      integer, intent(in) :: Limit !! gives an upper bound on the number of subintervals
                            !! in the partition of `(a,b)`, `limit>=npts2`
                            !! if `limit<npts2`, the routine will end with
                            !! ier = 6.
      integer, intent(in) :: Npts2 !! number equal to two more than the number of
                            !! user-supplied break points within the integration
                            !! range, `npts2>=2`.
                            !! if `npts2<2`, the routine will end with ier = 6.
      integer, intent(out) :: Ndin(Npts2) !! vector of dimension at least npts2, after first
                                 !! integration over the intervals `(pts(i)),pts(i+1)`,
                                 !! `i = 0,1, ..., npts2-2`, the error estimates over
                                 !! some of the intervals may have been increased
                                 !! artificially, in order to put their subdivision
                                 !! forward. if this happens for the subinterval
                                 !! numbered `k`, `ndin(k)` is put to 1, otherwise
                                 !! `ndin(k) = 0`.
      integer, intent(out) :: Neval !! number of integrand evaluations
      integer, intent(out) :: Level(Limit) !! vector of dimension at least `limit`, containing the
                                  !! subdivision levels of the subinterval, i.e. if
                                  !! `(aa,bb)` is a subinterval of `(p1,p2)` where `p1` as
                                  !! well as `p2` is a user-provided break point or
                                  !! integration limit, then `(aa,bb)` has level `l` if
                                  !! `abs(bb-aa) = abs(p2-p1)*2**(-l)`.

      real(dp) :: a, abseps, b, correc, defabs, &
               dres, ertest, resa, reseps, Result, &
               res3la(3), sign, temp, resabs
      integer :: i, id, ierro, ind1, ind2, ip1, iroff1, &
               iroff2, iroff3, j, jlow, jupbnd, k, ksgn, ktmin, &
               levcur, levmax, nint, nintp1, npts, nrmax
      real(dp) :: area1, a1, b1, defab1, error1 !! variable for the left subinterval
      real(dp) :: area2, a2, b2, defab2, error2 !! variable for the right subinterval
      real(dp) :: area12 !! `area1 + area2`
      real(dp) :: erro12 !! `error1 + error2`
      real(dp) :: rlist2(limexp + 2) !! array of dimension at least `limexp+2`
                              !! containing the part of the epsilon table which
                              !! is still needed for further computations.
      real(dp) :: erlast !! error on the interval currently subdivided
                     !! (before that subdivision has taken place)
      real(dp) :: errsum !! sum of the errors over the subintervals
      real(dp) :: errbnd !! requested accuracy `max(epsabs,epsrel*abs(result))`
      real(dp) :: area !! sum of the integrals over the subintervals
      real(dp) :: erlarg !! sum of the errors over the intervals larger
                     !! than the smallest interval considered up to now
      real(dp) :: errmax !! `elist(maxerr)`
      logical :: extrap !! logical variable denoting that the routine
                    !! is attempting to perform extrapolation. i.e.
                    !! before subdividing the smallest interval we
                    !! try to decrease the value of `erlarg`.
      logical :: noext !! logical variable denoting that extrapolation is
                   !! no longer allowed (true-value)
      integer :: maxerr !! pointer to the interval with largest error estimate
      integer :: nres !! number of calls to the extrapolation routine
      integer :: numrl2 !! number of elements in `rlist2`. if an appropriate
                    !! approximation to the compounded integral has
                    !! been obtained, it is put in `rlist2(numrl2)` after
                    !! `numrl2` has been increased by one.

      ! test on validity of parameters

      Ier = 0
      Neval = 0
      Last = 0
      Result = 0.0_dp
      Abserr = 0.0_dp
      Alist(1) = a
      Blist(1) = b
      Rlist(1) = 0.0_dp
      Elist(1) = 0.0_dp
      Iord(1) = 0
      Level(1) = 0
      npts = Npts2 - 2
      if (Npts2 < 2 .or. Limit <= npts .or. &
         (Epsabs <= 0.0_dp .and. Epsrel < max(50.0_dp*epmach, 0.5e-28_dp))) &
         Ier = 6
      if (Ier == 6) return

      ! if any break points are provided, sort them into an
      ! ascending sequence.

      sign = 1.0_dp
      if (a > b) sign = -1.0_dp
      Pts(1) = min(a, b)
      if (npts /= 0) then
         do i = 1, npts
            Pts(i + 1) = Points(i)
         end do
      end if
      Pts(npts + 2) = max(a, b)
      nint = npts + 1
      a1 = Pts(1)
      if (npts /= 0) then
         nintp1 = nint + 1
         do i = 1, nint
            ip1 = i + 1
            do j = ip1, nintp1
               if (Pts(i) > Pts(j)) then
                  temp = Pts(i)
                  Pts(i) = Pts(j)
                  Pts(j) = temp
               end if
            end do
         end do
         if (Pts(1) /= min(a, b) .or. Pts(nintp1) /= max(a, b)) Ier = 6
         if (Ier == 6) return
      end if

      main : block

         ! compute first integral and error approximations.

         resabs = 0.0_dp
         do i = 1, nint
            b1 = Pts(i + 1)
            call dqk21(f, a1, b1, area1, error1, defabs, resa)
            Abserr = Abserr + error1
            Result = Result + area1
            Ndin(i) = 0
            if (error1 == resa .and. error1 /= 0.0_dp) Ndin(i) = 1
            resabs = resabs + defabs
            Level(i) = 0
            Elist(i) = error1
            Alist(i) = a1
            Blist(i) = b1
            Rlist(i) = area1
            Iord(i) = i
            a1 = b1
         end do
         errsum = 0.0_dp
         do i = 1, nint
            if (Ndin(i) == 1) Elist(i) = Abserr
            errsum = errsum + Elist(i)
         end do

         ! test on accuracy.

         Last = nint
         Neval = 21*nint
         dres = abs(Result)
         errbnd = max(Epsabs, Epsrel*dres)
         if (Abserr <= 100.0_dp*epmach*resabs .and. Abserr > errbnd) Ier = 2
         if (nint /= 1) then
         do i = 1, npts
            jlow = i + 1
            ind1 = Iord(i)
            do j = jlow, nint
               ind2 = Iord(j)
               if (Elist(ind1) <= Elist(ind2)) then
                  ind1 = ind2
                  k = j
               end if
            end do
            if (ind1 /= Iord(i)) then
               Iord(k) = Iord(i)
               Iord(i) = ind1
            end if
         end do
         if (Limit < Npts2) Ier = 1
         end if
         if (Ier /= 0 .or. Abserr <= errbnd) exit main

         ! initialization

         rlist2(1) = Result
         maxerr = Iord(1)
         errmax = Elist(maxerr)
         area = Result
         nrmax = 1
         nres = 0
         numrl2 = 1
         ktmin = 0
         extrap = .false.
         noext = .false.
         erlarg = errsum
         ertest = errbnd
         levmax = 1
         iroff1 = 0
         iroff2 = 0
         iroff3 = 0
         ierro = 0
         Abserr = oflow
         ksgn = -1
         if (dres >= (1.0_dp - 50.0_dp*epmach)*resabs) ksgn = 1

         ! main do-loop

         loop: do Last = Npts2, Limit

            ! bisect the subinterval with the nrmax-th largest error
            ! estimate.

            levcur = Level(maxerr) + 1
            a1 = Alist(maxerr)
            b1 = 0.5_dp*(Alist(maxerr) + Blist(maxerr))
            a2 = b1
            b2 = Blist(maxerr)
            erlast = errmax
            call dqk21(f, a1, b1, area1, error1, resa, defab1)
            call dqk21(f, a2, b2, area2, error2, resa, defab2)

            ! improve previous approximations to integral
            ! and error and test for accuracy.

            Neval = Neval + 42
            area12 = area1 + area2
            erro12 = error1 + error2
            errsum = errsum + erro12 - errmax
            area = area + area12 - Rlist(maxerr)
            if (defab1 /= error1 .and. defab2 /= error2) then
               if (abs(Rlist(maxerr) - area12) <= 0.1e-4_dp*abs(area12) .and. &
                  erro12 >= 0.99_dp*errmax) then
                  if (extrap) iroff2 = iroff2 + 1
                  if (.not. extrap) iroff1 = iroff1 + 1
               end if
               if (Last > 10 .and. erro12 > errmax) iroff3 = iroff3 + 1
            end if
            Level(maxerr) = levcur
            Level(Last) = levcur
            Rlist(maxerr) = area1
            Rlist(Last) = area2
            errbnd = max(Epsabs, Epsrel*abs(area))

            ! test for roundoff error and eventually set error flag.

            if (iroff1 + iroff2 >= 10 .or. iroff3 >= 20) Ier = 2
            if (iroff2 >= 5) ierro = 3

            ! set error flag in the case that the number of
            ! subintervals equals limit.

            if (Last == Limit) Ier = 1

            ! set error flag in the case of bad integrand behaviour
            ! at a point of the integration range

            if (max(abs(a1), abs(b2)) <= (1.0_dp + 100.0_dp*epmach) &
               *(abs(a2) + 1000.0_dp*uflow)) Ier = 4

            ! append the newly-created intervals to the list.

            if (error2 > error1) then
               Alist(maxerr) = a2
               Alist(Last) = a1
               Blist(Last) = b1
               Rlist(maxerr) = area2
               Rlist(Last) = area1
               Elist(maxerr) = error2
               Elist(Last) = error1
            else
               Alist(Last) = a2
               Blist(maxerr) = b1
               Blist(Last) = b2
               Elist(maxerr) = error1
               Elist(Last) = error2
            end if

            ! call subroutine dqpsrt to maintain the descending ordering
            ! in the list of error estimates and select the subinterval
            ! with nrmax-th largest error estimate (to be bisected next).

            call dqpsrt(Limit, Last, maxerr, errmax, Elist, Iord, nrmax)
            ! ***jump out of do-loop
            if (errsum <= errbnd) then
               ! compute global integral sum.
               Result = sum(Rlist(1:Last))
               Abserr = errsum
               exit main
            end if
            ! ***jump out of do-loop
            if (Ier /= 0) exit loop
            if (.not. (noext)) then
               erlarg = erlarg - erlast
               if (levcur + 1 <= levmax) erlarg = erlarg + erro12
               if (.not. (extrap)) then
                  ! test whether the interval to be bisected next is the
                  ! smallest interval.
                  if (Level(maxerr) + 1 <= levmax) cycle loop
                  extrap = .true.
                  nrmax = 2
               end if
               if (ierro /= 3 .and. erlarg > ertest) then
                  ! the smallest interval has the largest error.
                  ! before bisecting decrease the sum of the errors over
                  ! the larger intervals (erlarg) and perform extrapolation.
                  id = nrmax
                  jupbnd = Last
                  if (Last > (2 + Limit/2)) jupbnd = Limit + 3 - Last
                  do k = id, jupbnd
                     maxerr = Iord(nrmax)
                     errmax = Elist(maxerr)
                     ! ***jump out of do-loop
                     if (Level(maxerr) + 1 <= levmax) cycle loop
                     nrmax = nrmax + 1
                  end do
               end if

               ! perform extrapolation.

               numrl2 = numrl2 + 1
               rlist2(numrl2) = area
               if (numrl2 > 2) then
                  call dqelg(numrl2, rlist2, reseps, abseps, res3la, nres)
                  ktmin = ktmin + 1
                  if (ktmin > 5 .and. Abserr < 0.1e-02_dp*errsum) Ier = 5
                  if (abseps < Abserr) then
                     ktmin = 0
                     Abserr = abseps
                     Result = reseps
                     correc = erlarg
                     ertest = max(Epsabs, Epsrel*abs(reseps))
                     ! ***jump out of do-loop
                     if (Abserr < ertest) exit loop
                  end if
                  ! prepare bisection of the smallest interval.
                  if (numrl2 == 1) noext = .true.
                  if (Ier >= 5) exit loop
               end if
               maxerr = Iord(1)
               errmax = Elist(maxerr)
               nrmax = 1
               extrap = .false.
               levmax = levmax + 1
               erlarg = errsum
            end if

         end do loop

         ! set the final result.

         if (Abserr /= oflow) then
            if ((Ier + ierro) /= 0) then
               if (ierro == 3) Abserr = Abserr + correc
               if (Ier == 0) Ier = 3
               if (Result == 0.0_dp .or. area == 0.0_dp) then
                  if (Abserr > errsum) then
                     ! compute global integral sum.
                     Result = sum(Rlist(1:Last))
                     Abserr = errsum
                     exit main
                  end if
                  if (area == 0.0_dp) exit main
               elseif (Abserr/abs(Result) > errsum/abs(area)) then
                  ! compute global integral sum.
                  Result = sum(Rlist(1:Last))
                  Abserr = errsum
                  exit main
               end if
            end if

            ! test on divergence.

            if (ksgn /= (-1) .or. max(abs(Result), abs(area)) &
               > resabs*0.01_dp) then
               if (0.01_dp > (Result/area) .or. (Result/area) > 100.0_dp .or. &
                  errsum > abs(area)) Ier = 6
            end if

         else
            ! compute global integral sum.
            Result = sum(Rlist(1:Last))
            Abserr = errsum
         end if

      end block main

      if (Ier > 2) Ier = Ier - 1
      Result = Result*sign

   end subroutine dqagpe

   subroutine dqagse(f, a, b, Epsabs, Epsrel, Limit, Result, Abserr, Neval, &
                 Ier, Alist, Blist, Rlist, Elist, Iord, Last)
      implicit none

      class(scalar_function), intent(inout) :: f !! function subprogram defining the integrand
                      !! function `f%eval(x)`.
      real(dp), intent(in) :: a !! lower limit of integration
      real(dp), intent(in) :: b !! upper limit of integration
      real(dp), intent(in) :: Epsabs !! absolute accuracy requested
      real(dp), intent(in) :: Epsrel !! relative accuracy requested
                              !! if `epsabs<=0`
                              !! and `epsrel<max(50*rel.mach.acc.,0.5e-28)`,
                              !! the routine will end with ier = 6.
      integer, intent(in) :: Limit !! gives an upperbound on the number of subintervals
                            !! in the partition of `(a,b)`
      real(dp), intent(out) :: Result !! approximation to the integral
      integer, intent(out) :: Neval !! number of integrand evaluations
      real(dp), intent(out) :: Abserr !! estimate of the modulus of the absolute error,
                              !! which should equal or exceed `abs(i-result)`
      real(dp), intent(out) :: Alist(Limit) !! vector of dimension at least `limit`, the first
                                   !! `last` elements of which are the left end points
                                   !! of the subintervals in the partition of the
                                   !! given integration range (a,b)
      real(dp), intent(out) :: Blist(Limit) !! vector of dimension at least `limit`, the first
                                   !! `last` elements of which are the right end points
                                   !! of the subintervals in the partition of the given
                                   !! integration range (a,b)
      real(dp), intent(out) :: Elist(Limit) !! vector of dimension at least `limit`, the first
                                   !! `last` elements of which are the moduli of the
                                   !! absolute error estimates on the subintervals
      real(dp), intent(out) :: Rlist(Limit) !! vector of dimension at least `limit`, the first
                                   !! `last` elements of which are the integral
                                   !! approximations on the subintervals
      integer, intent(out) :: Ier !! * ier = 0 normal and reliable termination of the
                           !!   routine. it is assumed that the requested
                           !!   accuracy has been achieved.
                           !! * ier>0 abnormal termination of the routine
                           !!   the estimates for integral and error are
                           !!   less reliable. it is assumed that the
                           !!   requested accuracy has not been achieved.
                           !!
                           !! error messages:
                           !! * ier = 1 maximum number of subdivisions allowed
                           !!   has been achieved. one can allow more sub-
                           !!   divisions by increasing the value of limit
                           !!   (and taking the according dimension
                           !!   adjustments into account). however, if
                           !!   this yields no improvement it is advised
                           !!   to analyze the integrand in order to
                           !!   determine the integration difficulties. if
                           !!   the position of a local difficulty can be
                           !!   determined (e.g. singularity,
                           !!   discontinuity within the interval) one
                           !!   will probably gain from splitting up the
                           !!   interval at this point and calling the
                           !!   integrator on the subranges. if possible,
                           !!   an appropriate special-purpose integrator
                           !!   should be used, which is designed for
                           !!   handling the type of difficulty involved.
                           !! * ier = 2 the occurrence of roundoff error is
                           !!   detected, which prevents the requested
                           !!   tolerance from being achieved.
                           !!   the error may be under-estimated.
                           !! * ier = 3 extremely bad integrand behaviour
                           !!   occurs at some points of the integration
                           !!   interval.
                           !! * ier = 4 the algorithm does not converge.
                           !!   roundoff error is detected in the
                           !!   extrapolation table.
                           !!   it is presumed that the requested
                           !!   tolerance cannot be achieved, and that the
                           !!   returned result is the best which can be
                           !!   obtained.
                           !! * ier = 5 the integral is probably divergent, or
                           !!   slowly convergent. it must be noted that
                           !!   divergence can occur with any other value
                           !!   of ier.
                           !! * ier = 6 the input is invalid, because
                           !!   `epsabs<=0` and
                           !!   `epsrel<max(50*rel.mach.acc.,0.5e-28)`.
                           !!   `result`, `abserr`, `neval`, `last`, `rlist(1)`,
                           !!   `iord(1)` and `elist(1)` are set to zero.
                           !!   `alist(1)` and `blist(1)` are set to a and b
                           !!   respectively.
      integer, intent(out) :: Iord(Limit) !! vector of dimension at least `limit`, the first `k`
                                 !! elements of which are pointers to the
                                 !! error estimates over the subintervals,
                                 !! such that `elist(iord(1)), ..., elist(iord(k))`
                                 !! form a decreasing sequence, with `k = last`
                                 !! if `last<=(limit/2+2)`, and `k = limit+1-last`
                                 !! otherwise
      integer, intent(out) :: Last !! number of subintervals actually produced in the
                            !! subdivision process

      real(dp) :: abseps, correc, defabs, dres, &
               ertest, resabs, reseps, res3la(3)
      integer :: id, ierro, iroff1, iroff2, iroff3, &
               jupbnd, k, ksgn, ktmin, nrmax
      real(dp) :: area12 !! `area1 + area2`
      real(dp) :: erro12 !! `error1 + error2`
      real(dp) :: area1, a1, b1, defab1, error1 !! variable for the left interval
      real(dp) :: area2, a2, b2, defab2, error2 !! variable for the right interval
      real(dp) :: rlist2(limexp + 2) !! array of dimension at least `limexp+2` containing
                              !! the part of the epsilon table which is still
                              !! needed for further computations.
      integer :: maxerr !! pointer to the interval with largest error estimate
      integer :: nres !! number of calls to the extrapolation routine
      integer :: numrl2 !! number of elements currently in `rlist2`. if an
                    !! appropriate approximation to the compounded
                    !! integral has been obtained it is put in
                    !! `rlist2(numrl2)` after `numrl2` has been increased
                    !! by one.
      real(dp) :: errmax !! elist(maxerr)
      real(dp) :: erlast !! error on the interval currently subdivided
                     !! (before that subdivision has taken place)
      real(dp) :: area !! sum of the integrals over the subintervals
      real(dp) :: errsum !! sum of the errors over the subintervals
      real(dp) :: errbnd !! requested accuracy `max(epsabs,epsrel*abs(result))`
      real(dp) :: small !! length of the smallest interval considered up
                    !! to now, multiplied by 1.5
      real(dp) :: erlarg !! sum of the errors over the intervals larger
                     !! than the smallest interval considered up to now
      logical :: extrap !! logical variable denoting that the routine is
                    !! attempting to perform extrapolation i.e. before
                    !! subdividing the smallest interval we try to
                    !! decrease the value of `erlarg`.
      logical :: noext !! logical variable denoting that extrapolation
                   !! is no longer allowed (true value)

      ! test on validity of parameters

      Ier = 0
      Neval = 0
      Last = 0
      Result = 0.0_dp
      Abserr = 0.0_dp
      Alist(1) = a
      Blist(1) = b
      Rlist(1) = 0.0_dp
      Elist(1) = 0.0_dp
      if (Epsabs <= 0.0_dp .and. Epsrel < max(50.0_dp*epmach, 0.5e-28_dp)) Ier = 6
      if (Ier == 6) return

      main : block

         ! first approximation to the integral

         ierro = 0
         call dqk21(f, a, b, Result, Abserr, defabs, resabs)

         ! test on accuracy.

         dres = abs(Result)
         errbnd = max(Epsabs, Epsrel*dres)
         Last = 1
         Rlist(1) = Result
         Elist(1) = Abserr
         Iord(1) = 1
         if (Abserr <= 100.0_dp*epmach*defabs .and. Abserr > errbnd) &
            Ier = 2
         if (Limit == 1) Ier = 1
         if (Ier /= 0 .or. (Abserr <= errbnd .and. Abserr /= resabs) .or. &
            Abserr == 0.0_dp) then
            Neval = 42*Last - 21
            return
         end if

         ! initialization

         rlist2(1) = Result
         errmax = Abserr
         maxerr = 1
         area = Result
         errsum = Abserr
         Abserr = oflow
         nrmax = 1
         nres = 0
         numrl2 = 2
         ktmin = 0
         extrap = .false.
         noext = .false.
         iroff1 = 0
         iroff2 = 0
         iroff3 = 0
         ksgn = -1
         if (dres >= (1.0_dp - 50.0_dp*epmach)*defabs) ksgn = 1

         ! main do-loop

         loop: do Last = 2, Limit

            ! bisect the subinterval with the nrmax-th largest error
            ! estimate.

            a1 = Alist(maxerr)
            b1 = 0.5_dp*(Alist(maxerr) + Blist(maxerr))
            a2 = b1
            b2 = Blist(maxerr)
            erlast = errmax
            call dqk21(f, a1, b1, area1, error1, resabs, defab1)
            call dqk21(f, a2, b2, area2, error2, resabs, defab2)

            ! improve previous approximations to integral
            ! and error and test for accuracy.

            area12 = area1 + area2
            erro12 = error1 + error2
            errsum = errsum + erro12 - errmax
            area = area + area12 - Rlist(maxerr)
            if (defab1 /= error1 .and. defab2 /= error2) then
               if (abs(Rlist(maxerr) - area12) <= 0.1e-4_dp*abs(area12) &
                  .and. erro12 >= 0.99_dp*errmax) then
                  if (extrap) iroff2 = iroff2 + 1
                  if (.not. extrap) iroff1 = iroff1 + 1
               end if
               if (Last > 10 .and. erro12 > errmax) iroff3 = iroff3 + 1
            end if
            Rlist(maxerr) = area1
            Rlist(Last) = area2
            errbnd = max(Epsabs, Epsrel*abs(area))

            ! test for roundoff error and eventually set error flag.

            if (iroff1 + iroff2 >= 10 .or. iroff3 >= 20) Ier = 2
            if (iroff2 >= 5) ierro = 3

            ! set error flag in the case that the number of subintervals
            ! equals limit.

            if (Last == Limit) Ier = 1

            ! set error flag in the case of bad integrand behaviour
            ! at a point of the integration range.

            if (max(abs(a1), abs(b2)) <= (1.0_dp + 100.0_dp*epmach) &
               *(abs(a2) + 1000.0_dp*uflow)) Ier = 4

            ! append the newly-created intervals to the list.

            if (error2 > error1) then
               Alist(maxerr) = a2
               Alist(Last) = a1
               Blist(Last) = b1
               Rlist(maxerr) = area2
               Rlist(Last) = area1
               Elist(maxerr) = error2
               Elist(Last) = error1
            else
               Alist(Last) = a2
               Blist(maxerr) = b1
               Blist(Last) = b2
               Elist(maxerr) = error1
               Elist(Last) = error2
            end if

            ! call subroutine dqpsrt to maintain the descending ordering
            ! in the list of error estimates and select the subinterval
            ! with nrmax-th largest error estimate (to be bisected next).

            call dqpsrt(Limit, Last, maxerr, errmax, Elist, Iord, nrmax)
            ! ***jump out of do-loop
            if (errsum <= errbnd) exit main
            ! ***jump out of do-loop
            if (Ier /= 0) exit loop
            if (Last == 2) then
               small = abs(b - a)*0.375_dp
               erlarg = errsum
               ertest = errbnd
               rlist2(2) = area
            elseif (.not. (noext)) then
               erlarg = erlarg - erlast
               if (abs(b1 - a1) > small) erlarg = erlarg + erro12
               if (.not. (extrap)) then
                  ! test whether the interval to be bisected next is the
                  ! smallest interval.
                  if (abs(Blist(maxerr) - Alist(maxerr)) > small) cycle loop
                  extrap = .true.
                  nrmax = 2
               end if
               if (ierro /= 3 .and. erlarg > ertest) then
                  ! the smallest interval has the largest error.
                  ! before bisecting decrease the sum of the errors over the
                  ! larger intervals (erlarg) and perform extrapolation.
                  id = nrmax
                  jupbnd = Last
                  if (Last > (2 + Limit/2)) jupbnd = Limit + 3 - Last
                  do k = id, jupbnd
                     maxerr = Iord(nrmax)
                     errmax = Elist(maxerr)
                     ! ***jump out of do-loop
                     if (abs(Blist(maxerr) - Alist(maxerr)) > small) cycle loop
                     nrmax = nrmax + 1
                  end do
               end if

               ! perform extrapolation.

               numrl2 = numrl2 + 1
               rlist2(numrl2) = area
               call dqelg(numrl2, rlist2, reseps, abseps, res3la, nres)
               ktmin = ktmin + 1
               if (ktmin > 5 .and. Abserr < 0.1e-02_dp*errsum) Ier = 5
               if (abseps < Abserr) then
                  ktmin = 0
                  Abserr = abseps
                  Result = reseps
                  correc = erlarg
                  ertest = max(Epsabs, Epsrel*abs(reseps))
                  ! ***jump out of do-loop
                  if (Abserr <= ertest) exit loop
               end if

               ! prepare bisection of the smallest interval.

               if (numrl2 == 1) noext = .true.
               if (Ier == 5) exit loop
               maxerr = Iord(1)
               errmax = Elist(maxerr)
               nrmax = 1
               extrap = .false.
               small = small*0.5_dp
               erlarg = errsum
            end if
         end do loop

         ! set final result and error estimate.

         if (Abserr /= oflow) then
            if (Ier + ierro /= 0) then
               if (ierro == 3) Abserr = Abserr + correc
               if (Ier == 0) Ier = 3
               if (Result == 0.0_dp .or. area == 0.0_dp) then
                  if (Abserr > errsum) exit main
                  if (area == 0.0_dp) then
                     if (Ier > 2) Ier = Ier - 1
                     Neval = 42*Last - 21
                     return
                  end if
               elseif (Abserr/abs(Result) > errsum/abs(area)) then
                  exit main
               end if
            end if

            ! test on divergence.

            if (ksgn /= (-1) .or. max(abs(Result), abs(area)) &
               > defabs*0.01_dp) then
               if (0.01_dp > (Result/area) .or. (Result/area) &
                  > 100.0_dp .or. errsum > abs(area)) Ier = 6
            end if
            if (Ier > 2) Ier = Ier - 1
            Neval = 42*Last - 21
            return
         end if

      end block main

      ! compute global integral sum.

      Result = sum(Rlist(1:Last))
      Abserr = errsum
      if (Ier > 2) Ier = Ier - 1
      Neval = 42*Last - 21

   end subroutine dqagse

   subroutine dqelg(n, Epstab, Result, Abserr, Res3la, Nres)
      implicit none

      integer, intent(inout) :: n !! epstab(n) contains the new element in the
                           !! first column of the epsilon table.
      real(dp), intent(out) :: Abserr !! estimate of the absolute error computed from
                              !! result and the 3 previous results
      real(dp), intent(inout) :: Epstab(limexp + 2)
      ! vector of dimension 52 containing the elements
                                         !! of the two lower diagonals of the triangular
                                         !! epsilon table. the elements are numbered
                                         !! starting at the right-hand corner of the
                                         !! triangle.
      real(dp), intent(out) :: Result !! resulting approximation to the integral
      real(dp), intent(inout) :: Res3la(3) !! vector of dimension 3 containing the last 3
                                  !! results
      integer, intent(inout) :: Nres !! number of calls to the routine
                              !! (should be zero at first call)

      real(dp) :: delta1, delta2, delta3, epsinf, &
               err1, err2, err3, e0, e1, e1abs, &
               e2, e3, res, ss, tol1, tol2, tol3
      integer :: i, ib, ib2, ie, indx, k1, k2, k3, num

      integer :: newelm !! number of elements to be computed in the new diagonal
      real(dp) :: error !! `error = abs(e1-e0)+abs(e2-e1)+abs(new-e2)`

      ! result is the element in the new diagonal with least value of error

      ! e0     - the 4 elements on which the computation of a new
      ! e1       element in the epsilon table is based
      ! e2
      ! e3                 e0
      !              e3    e1    new
      !                    e2

      Nres = Nres + 1
      Abserr = oflow
      Result = Epstab(n)
      if (n >= 3) then
         Epstab(n + 2) = Epstab(n)
         newelm = (n - 1)/2
         Epstab(n) = oflow
         num = n
         k1 = n
         do i = 1, newelm
            k2 = k1 - 1
            k3 = k1 - 2
            res = Epstab(k1 + 2)
            e0 = Epstab(k3)
            e1 = Epstab(k2)
            e2 = res
            e1abs = abs(e1)
            delta2 = e2 - e1
            err2 = abs(delta2)
            tol2 = max(abs(e2), e1abs)*epmach
            delta3 = e1 - e0
            err3 = abs(delta3)
            tol3 = max(e1abs, abs(e0))*epmach
            if (err2 > tol2 .or. err3 > tol3) then
               e3 = Epstab(k1)
               Epstab(k1) = e1
               delta1 = e1 - e3
               err1 = abs(delta1)
               tol1 = max(e1abs, abs(e3))*epmach
               ! if two elements are very close to each other, omit
               ! a part of the table by adjusting the value of n
               if (err1 > tol1 .and. err2 > tol2 .and. err3 > tol3) then
                  ss = 1.0_dp/delta1 + 1.0_dp/delta2 - 1.0_dp/delta3
                  epsinf = abs(ss*e1)
                  ! test to detect irregular behaviour in the table, and
                  ! eventually omit a part of the table adjusting the value
                  ! of n.
                  if (epsinf > 0.1e-03_dp) then
                     ! compute a new element and eventually adjust
                     ! the value of result.
                     res = e1 + 1.0_dp/ss
                     Epstab(k1) = res
                     k1 = k1 - 2
                     error = err2 + abs(res - e2) + err3
                     if (error <= Abserr) then
                        Abserr = error
                        Result = res
                     end if
                     cycle
                  end if
               end if
               n = i + i - 1
               ! ***jump out of do-loop
               exit
            else
               ! if e0, e1 and e2 are equal to within machine
               ! accuracy, convergence is assumed.
               ! result = e2
               ! abserr = abs(e1-e0)+abs(e2-e1)
               Result = res
               Abserr = err2 + err3
               ! ***jump out of do-loop
               Abserr = max(Abserr, 5.0_dp*epmach*abs(Result))
               return
            end if
         end do

         ! shift the table.
         if (n == limexp) n = 2*(limexp/2) - 1
         ib = 1
         if ((num/2)*2 == num) ib = 2
         ie = newelm + 1
         do i = 1, ie
            ib2 = ib + 2
            Epstab(ib) = Epstab(ib2)
            ib = ib2
         end do
         if (num /= n) then
            indx = num - n + 1
            do i = 1, n
               Epstab(i) = Epstab(indx)
               indx = indx + 1
            end do
         end if
         if (Nres >= 4) then
            ! compute error estimate
            Abserr = abs(Result - Res3la(3)) + abs(Result - Res3la(2)) &
                   + abs(Result - Res3la(1))
            Res3la(1) = Res3la(2)
            Res3la(2) = Res3la(3)
            Res3la(3) = Result
         else
            Res3la(Nres) = Result
            Abserr = oflow
         end if
      end if

      Abserr = max(Abserr, 5.0_dp*epmach*abs(Result))

   end subroutine dqelg

   subroutine dqk15i(f, Boun, Inf, a, b, Result, Abserr, Resabs, Resasc)
      implicit none

      class(scalar_function), intent(inout) :: f
      ! function subprogram defining the integrand function `f%eval(x)`.
      real(dp), intent(in) :: Boun !! finite bound of original integration
                            !! range (set to zero if inf = +2)
      real(dp), intent(in) :: a !! lower limit for integration over subrange of `(0,1)`
      real(dp), intent(in) :: b !! upper limit for integration over subrange of `(0,1)`
      integer, intent(in) :: Inf !! * if inf = -1, the original interval is
                           !!   `(-infinity,bound)`,
                           !! * if inf = +1, the original interval is
                           !!   `(bound,+infinity)`,
                           !! * if inf = +2, the original interval is
                           !!   `(-infinity,+infinity)` and
                           !!
                           !! the integral is computed as the sum of two
                           !! integrals, one over `(-infinity,0)` and one over
                           !! `(0,+infinity)`.
      real(dp), intent(out) :: Result !! approximation to the integral i.
                              !! `result` is computed by applying the 15-point
                              !! kronrod rule(resk) obtained by optimal addition
                              !! of abscissae to the 7-point gauss rule(resg).
      real(dp), intent(out) :: Abserr !! estimate of the modulus of the absolute error,
                              !! which should equal or exceed `abs(i-result)`
      real(dp), intent(out) :: Resabs !! approximation to the integral j
      real(dp), intent(out) :: Resasc !! approximation to the integral of
                              !! `abs((transformed integrand)-i/(b-a))` over `(a,b)`

      real(dp) :: absc, dinf, fc, fsum, fv1(7), fv2(7)
      integer :: j
      real(dp) :: centr   !! mid point of the interval
      real(dp) :: hlgth   !! half-length of the interval
      real(dp) :: absc1   !! abscissa
      real(dp) :: absc2   !! abscissa
      real(dp) :: tabsc1  !! transformed abscissa
      real(dp) :: tabsc2  !! transformed abscissa
      real(dp) :: fval1   !! function value
      real(dp) :: fval2   !! function value
      real(dp) :: resg    !! result of the 7-point gauss formula
      real(dp) :: resk    !! result of the 15-point kronrod formula
      real(dp) :: reskh   !! approximation to the mean value of the transformed
                     !! integrand over `(a,b)`, i.e. to `i/(b-a)`

      ! the abscissae and weights are supplied for the interval
      ! (-1,1).  because of symmetry only the positive abscissae and
      ! their corresponding weights are given.

      real(dp), dimension(8), parameter :: wg = [ &
                                  0.00000000000000000000000000000000000000e0_dp, &
                                  1.29484966168869693270611432679082018329e-1_dp, &
                                  0.00000000000000000000000000000000000000e0_dp, &
                                  2.79705391489276667901467771423779582487e-1_dp, &
                                  0.00000000000000000000000000000000000000e0_dp, &
                                  3.81830050505118944950369775488975133878e-1_dp, &
                                  0.00000000000000000000000000000000000000e0_dp, &
                                  4.17959183673469387755102040816326530612e-1_dp]
                                  ! weights of the 7-point gauss rule, corresponding
                                                                      !! to the abscissae
                                                                      !! `xgk(2), xgk(4), ...`.
                                                                      !! `wg(1), wg(3), ...` are
                                                                      !! set to zero.

      real(dp), dimension(8), parameter :: xgk = [ &
                                  9.91455371120812639206854697526328516642e-1_dp, &
                                  9.49107912342758524526189684047851262401e-1_dp, &
                                  8.64864423359769072789712788640926201211e-1_dp, &
                                  7.41531185599394439863864773280788407074e-1_dp, &
                                  5.86087235467691130294144838258729598437e-1_dp, &
                                  4.05845151377397166906606412076961463347e-1_dp, &
                                  2.07784955007898467600689403773244913480e-1_dp, &
                                  0.00000000000000000000000000000000000000e0_dp]
                                  ! abscissae of the 15-point kronrod rule:
                                                                     !!
                                                                     !! * xgk(2), xgk(4), ...
                                                                     !! abscissae of the 7-point
                                                                     !!   gauss rule
                                                                     !! * xgk(1), xgk(3), ...
                                                                     !! abscissae which are
                                                                     !! optimally
                                                                     !! added to the 7-point
                                                                     !! gauss rule

      real(dp), dimension(8), parameter :: wgk = [ &
                                  2.29353220105292249637320080589695919936e-2_dp, &
                                  6.30920926299785532907006631892042866651e-2_dp, &
                                  1.04790010322250183839876322541518017444e-1_dp, &
                                  1.40653259715525918745189590510237920400e-1_dp, &
                                  1.69004726639267902826583426598550284106e-1_dp, &
                                  1.90350578064785409913256402421013682826e-1_dp, &
                                  2.04432940075298892414161999234649084717e-1_dp, &
                                  2.09482141084727828012999174891714263698e-1_dp]
                                  ! weights of the 15-point kronrod rule

      dinf = min(1, Inf)
      centr = 0.5_dp*(a + b)
      hlgth = 0.5_dp*(b - a)
      tabsc1 = Boun + dinf*(1.0_dp - centr)/centr
      fval1 = f%eval(tabsc1)
      if (Inf == 2) fval1 = fval1 + f%eval(-tabsc1)
      fc = (fval1/centr)/centr

      ! compute the 15-point kronrod approximation to
      ! the integral, and estimate the error.

      resg = wg(8)*fc
      resk = wgk(8)*fc
      Resabs = abs(resk)
      do j = 1, 7
         absc = hlgth*xgk(j)
         absc1 = centr - absc
         absc2 = centr + absc
         tabsc1 = Boun + dinf*(1.0_dp - absc1)/absc1
         tabsc2 = Boun + dinf*(1.0_dp - absc2)/absc2
         fval1 = f%eval(tabsc1)
         fval2 = f%eval(tabsc2)
         if (Inf == 2) then
            fval1 = fval1 + f%eval(-tabsc1)
            fval2 = fval2 + f%eval(-tabsc2)
         end if
         fval1 = (fval1/absc1)/absc1
         fval2 = (fval2/absc2)/absc2
         fv1(j) = fval1
         fv2(j) = fval2
         fsum = fval1 + fval2
         resg = resg + wg(j)*fsum
         resk = resk + wgk(j)*fsum
         Resabs = Resabs + wgk(j)*(abs(fval1) + abs(fval2))
      end do
      reskh = resk*0.5_dp
      Resasc = wgk(8)*abs(fc - reskh)
      do j = 1, 7
         Resasc = Resasc + wgk(j) &
                *(abs(fv1(j) - reskh) + abs(fv2(j) - reskh))
      end do
      Result = resk*hlgth
      Resasc = Resasc*hlgth
      Resabs = Resabs*hlgth
      Abserr = abs((resk - resg)*hlgth)
      if (Resasc /= 0.0_dp .and. Abserr /= 0.0_dp) &
         Abserr = Resasc*min(1.0_dp, (200.0_dp*Abserr/Resasc)**1.5_dp)
      if (Resabs > uflow/(50.0_dp*epmach)) &
         Abserr = max((epmach*50.0_dp)*Resabs, Abserr)

   end subroutine dqk15i

   subroutine dqk21(f, a, b, Result, Abserr, Resabs, Resasc)
      implicit none

      class(scalar_function), intent(inout) :: f
      ! function subprogram defining the integrand function `f%eval(x)`.
      real(dp), intent(in) :: a !! lower limit of integration
      real(dp), intent(in) :: b !! upper limit of integration
      real(dp), intent(out) :: Result !! approximation to the integral i
                              !! `result` is computed by applying the 21-point
                              !! kronrod rule (resk) obtained by optimal addition
                              !! of abscissae to the 10-point gauss rule (resg).
      real(dp), intent(out) :: Abserr !! estimate of the modulus of the absolute error,
                              !! which should not exceed `abs(i-result)`
      real(dp), intent(out) :: Resabs !! approximation to the integral j
      real(dp), intent(out) :: Resasc !! approximation to the integral of `abs(f-i/(b-a))`
                              !! over `(a,b)`

      real(dp) :: dhlgth, fc, fsum, fv1(10), fv2(10)
      integer :: j, jtw, jtwm1
      real(dp) :: centr !! mid point of the interval
      real(dp) :: hlgth !! half-length of the interval
      real(dp) :: absc !! abscissa
      real(dp) :: fval1 !! function value
      real(dp) :: fval2 !! function value
      real(dp) :: resg !! result of the 10-point gauss formula
      real(dp) :: resk !! result of the 21-point kronrod formula
      real(dp) :: reskh !! approximation to the mean value of `f` over `(a,b)`, i.e. to `i/(b-a)`

      ! the abscissae and weights are given for the interval (-1,1).
      ! because of symmetry only the positive abscissae and their
      ! corresponding weights are given.

      real(dp), dimension(5), parameter :: wg = [ &
                                  6.66713443086881375935688098933317928579e-2_dp, &
                                  1.49451349150580593145776339657697332403e-1_dp, &
                                  2.19086362515982043995534934228163192459e-1_dp, &
                                  2.69266719309996355091226921569469352860e-1_dp, &
                                  2.95524224714752870173892994651338329421e-1_dp]
                                  ! weights of the 10-point gauss rule

      real(dp), dimension(11), parameter :: xgk = [ &
                                   9.95657163025808080735527280689002847921e-1_dp, &
                                   9.73906528517171720077964012084452053428e-1_dp, &
                                   9.30157491355708226001207180059508346225e-1_dp, &
                                   8.65063366688984510732096688423493048528e-1_dp, &
                                   7.80817726586416897063717578345042377163e-1_dp, &
                                   6.79409568299024406234327365114873575769e-1_dp, &
                                   5.62757134668604683339000099272694140843e-1_dp, &
                                   4.33395394129247190799265943165784162200e-1_dp, &
                                   2.94392862701460198131126603103865566163e-1_dp, &
                                   1.48874338981631210884826001129719984618e-1_dp, &
                                   0.00000000000000000000000000000000000000e0_dp]
                                   ! abscissae of the 21-point kronrod rule:
                                                                      !!
                                                                      !! * xgk(2), xgk(4), ...
                                                                      !! abscissae of the
                                                                      !! 10-point
                                                                      !!   gauss rule
                                                                      !! * xgk(1), xgk(3), ...
                                                                      !! abscissae which are
                                                                      !! optimally
                                                                      !! added to the 10-point
                                                                      !! gauss rule

      real(dp), dimension(11), parameter :: wgk = [ &
                                   1.16946388673718742780643960621920483962e-2_dp, &
                                   3.25581623079647274788189724593897606174e-2_dp, &
                                   5.47558965743519960313813002445801763737e-2_dp, &
                                   7.50396748109199527670431409161900093952e-2_dp, &
                                   9.31254545836976055350654650833663443900e-2_dp, &
                                   1.09387158802297641899210590325804960272e-1_dp, &
                                   1.23491976262065851077958109831074159512e-1_dp, &
                                   1.34709217311473325928054001771706832761e-1_dp, &
                                   1.42775938577060080797094273138717060886e-1_dp, &
                                   1.47739104901338491374841515972068045524e-1_dp, &
                                   1.49445554002916905664936468389821203745e-1_dp]
                                   ! weights of the 21-point kronrod rule

      centr = 0.5_dp*(a + b)
      hlgth = 0.5_dp*(b - a)
      dhlgth = abs(hlgth)

      ! compute the 21-point kronrod approximation to
      ! the integral, and estimate the absolute error.

      resg = 0.0_dp
      fc = f%eval(centr)
      resk = wgk(11)*fc
      Resabs = abs(resk)
      do j = 1, 5
         jtw = 2*j
         absc = hlgth*xgk(jtw)
         fval1 = f%eval(centr - absc)
         fval2 = f%eval(centr + absc)
         fv1(jtw) = fval1
         fv2(jtw) = fval2
         fsum = fval1 + fval2
         resg = resg + wg(j)*fsum
         resk = resk + wgk(jtw)*fsum
         Resabs = Resabs + wgk(jtw)*(abs(fval1) + abs(fval2))
      end do
      do j = 1, 5
         jtwm1 = 2*j - 1
         absc = hlgth*xgk(jtwm1)
         fval1 = f%eval(centr - absc)
         fval2 = f%eval(centr + absc)
         fv1(jtwm1) = fval1
         fv2(jtwm1) = fval2
         fsum = fval1 + fval2
         resk = resk + wgk(jtwm1)*fsum
         Resabs = Resabs + wgk(jtwm1)*(abs(fval1) + abs(fval2))
      end do
      reskh = resk*0.5_dp
      Resasc = wgk(11)*abs(fc - reskh)
      do j = 1, 10
         Resasc = Resasc + wgk(j) &
                *(abs(fv1(j) - reskh) + abs(fv2(j) - reskh))
      end do
      Result = resk*hlgth
      Resabs = Resabs*dhlgth
      Resasc = Resasc*dhlgth
      Abserr = abs((resk - resg)*hlgth)
      if (Resasc /= 0.0_dp .and. Abserr /= 0.0_dp) &
         Abserr = Resasc*min(1.0_dp, (200.0_dp*Abserr/Resasc)**1.5_dp)
      if (Resabs > uflow/(50.0_dp*epmach)) &
         Abserr = max((epmach*50.0_dp)*Resabs, Abserr)

   end subroutine dqk21

   subroutine dqpsrt(Limit, Last, Maxerr, Ermax, Elist, Iord, Nrmax)
      implicit none

      integer, intent(in) :: Limit !! maximum number of error estimates the list can contain
      integer, intent(in) :: Last !! number of error estimates currently in the list
      integer, intent(inout) :: Maxerr !! `maxerr` points to the `nrmax`-th largest error
                               !! estimate currently in the list
      real(dp), intent(out) :: Ermax !! `nrmax`-th largest error estimate
                              !! `ermax = elist(maxerr)`
      real(dp), intent(in) :: Elist(Last) !! vector of dimension `last` containing
                                 !! the error estimates
      integer, intent(inout) :: Iord(Last) !! vector of dimension `last`, the first `k` elements
                                  !! of which contain pointers to the error
                                  !! estimates, such that
                                  !! `elist(iord(1)),...,  elist(iord(k))`
                                  !! form a decreasing sequence, with
                                  !! `k = last` if `last<=(limit/2+2)`, and
                                  !! `k = limit+1-last` otherwise
      integer, intent(inout) :: Nrmax !! `maxerr = iord(nrmax)`

      real(dp) :: errmax, errmin
      integer :: i, ibeg, ido, isucc, j, jbnd, jupbn, k

      main : block

         ! check whether the list contains more than
         ! two error estimates.

         if (Last > 2) then

            ! this part of the routine is only executed if, due to a
            ! difficult integrand, subdivision increased the error
            ! estimate. in the normal case the insert procedure should
            ! start after the nrmax-th largest error estimate.

            errmax = Elist(Maxerr)
            if (Nrmax /= 1) then
               ido = Nrmax - 1
               do i = 1, ido
                  isucc = Iord(Nrmax - 1)
                  ! ***jump out of do-loop
                  if (errmax <= Elist(isucc)) exit
                  Iord(Nrmax) = isucc
                  Nrmax = Nrmax - 1
               end do
            end if

            ! compute the number of elements in the list to be maintained
            ! in descending order. this number depends on the number of
            ! subdivisions still allowed.

            jupbn = Last
            if (Last > (Limit/2 + 2)) jupbn = Limit + 3 - Last
            errmin = Elist(Last)

            ! insert errmax by traversing the list top-down,
            ! starting comparison from the element elist(iord(nrmax+1)).

            jbnd = jupbn - 1
            ibeg = Nrmax + 1
            if (ibeg <= jbnd) then
               do i = ibeg, jbnd
                  isucc = Iord(i)
                  ! ***jump out of do-loop
                  if (errmax >= Elist(isucc)) then
                     ! insert errmin by traversing the list bottom-up.
                     Iord(i - 1) = Maxerr
                     k = jbnd
                     do j = i, jbnd
                        isucc = Iord(k)
                        ! ***jump out of do-loop
                        if (errmin < Elist(isucc)) then
                           Iord(k + 1) = Last
                           exit main
                        end if
                        Iord(k + 1) = isucc
                        k = k - 1
                     end do
                     Iord(i) = Last
                     exit main
                  end if
                  Iord(i - 1) = isucc
               end do
            end if
            Iord(jbnd) = Maxerr
            Iord(jupbn) = Last
         else
            Iord(1) = 1
            Iord(2) = 2
         end if

      end block main

      ! set maxerr and ermax.
      Maxerr = Iord(Nrmax)
      Ermax = Elist(Maxerr)

   end subroutine dqpsrt
!> scipy.integrate.quad(f, a, b, epsabs, epsrel, limit, points): dqagse on a finite
!> interval, dqagie when a bound is infinite and dqagpe when break points are given (points
!> outside (a, b) are ignored, duplicates removed). ier is QUADPACK's error flag (0 = success).
function quad(f, a, b, epsabs, epsrel, limit, points, abserr, ier, neval) result(res)
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   class(scalar_function), intent(inout) :: f
   real(dp), intent(in) :: a, b
   real(dp), intent(in), optional :: epsabs, epsrel
   integer, intent(in), optional :: limit
   real(dp), intent(in), optional :: points(:)
   real(dp), intent(out), optional :: abserr
   integer, intent(out), optional :: ier, neval
   real(dp) :: res
   real(dp) :: ea, er, err, bound
   integer :: lim, ie, ne, last, inf, npts2, i, j, np
   real(dp), allocatable :: alist(:), blist(:), rlist(:), elist(:), pts(:), pp(:)
   integer, allocatable :: iord(:), level(:), ndin(:)
   ea = 1.49e-8_dp
   er = 1.49e-8_dp
   lim = 50
   if (present(epsabs)) ea = epsabs
   if (present(epsrel)) er = epsrel
   if (present(limit)) lim = limit
   allocate (alist(lim), blist(lim), rlist(lim), elist(lim), iord(lim), level(lim))
   if (ieee_is_finite(a) .and. ieee_is_finite(b)) then
      if (present(points)) then
         ! unique sorted points strictly inside (a, b), then two zeros (scipy's convention)
         allocate (pp(size(points)))
         np = 0
         do i = 1, size(points)
            if (.not. (points(i) > a .and. points(i) < b)) cycle
            if (np > 0) then
               if (any(pp(1:np) == points(i))) cycle
            end if
            np = np + 1
            pp(np) = points(i)
         end do
         do i = 2, np
            bound = pp(i)
            j = i - 1
            do while (j >= 1)
               if (pp(j) <= bound) exit
               pp(j + 1) = pp(j)
               j = j - 1
            end do
            pp(j + 1) = bound
         end do
         npts2 = np + 2
         pp = [pp(1:np), 0.0_dp, 0.0_dp]
         allocate (pts(npts2), ndin(npts2))
         call dqagpe(f, a, b, npts2, pp, ea, er, lim, res, err, ne, ie, alist, blist, &
            rlist, elist, pts, iord, level, ndin, last)
      else
         call dqagse(f, a, b, ea, er, lim, res, err, ne, ie, alist, blist, rlist, elist, &
            iord, last)
      end if
   else
      if (ieee_is_finite(a)) then
         inf = 1
         bound = a
      else if (ieee_is_finite(b)) then
         inf = -1
         bound = b
      else
         inf = 2
         bound = 0.0_dp
      end if
      call dqagie(f, bound, inf, ea, er, lim, res, err, ne, ie, alist, blist, rlist, elist, &
         iord, last)
   end if
   if (present(abserr)) abserr = err
   if (present(ier)) ier = ie
   if (present(neval)) neval = ne
end function quad

end module skf_quadpack
