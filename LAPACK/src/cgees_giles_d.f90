!  CGEES_D: Forward-mode differentiated CGEES (single precision complex)
!
!  =====================================================================
SUBROUTINE CGEES_D(jobvs, sort, select, n, a, ad, lda, sdim, w, wd, &
                   vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n
  INTEGER, INTENT(OUT) :: sdim, info
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(IN) :: ad(lda, *)
  COMPLEX, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: vs(ldvs, *), vsd(ldvs, *)
  COMPLEX :: work(*), workd(*)
  REAL :: rwork(*), rworkd(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: EIG_TOL = 1.0E-5

  INTEGER :: i, j, lwmin
  REAL :: diff_mag
  COMPLEX, ALLOCATABLE :: dT(:,:), temp(:,:)

  LOGICAL :: LSAME
  EXTERNAL :: CGEES, LSAME, CGEMM

  IF (N <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 2 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < lwmin) THEN
    INFO = -16
    RETURN
  END IF

  CALL CGEES(jobvs, sort, select, N, A, LDA, SDIM, W, VS, LDVS, &
             WORK, LWORK, RWORK, BWORK, INFO)

  IF (INFO /= 0) RETURN

  ALLOCATE(dT(N, N), temp(N, N))

  DO i = 1, N
    WD(i) = CZERO
    DO j = 1, N
      vsd(j, i) = CZERO
    END DO
  END DO

  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -200
        DEALLOCATE(dT, temp)
        RETURN
      END IF
    END DO
  END DO

  CALL CGEMM('N', 'N', N, N, N, CONE, AD, LDA, VS, LDVS, CZERO, temp, N)
  CALL CGEMM('C', 'N', N, N, N, CONE, VS, LDVS, temp, N, CZERO, dT, N)

  DO i = 1, N
    WD(i) = dT(i, i)
  END DO

  DEALLOCATE(dT, temp)

END SUBROUTINE CGEES_D








