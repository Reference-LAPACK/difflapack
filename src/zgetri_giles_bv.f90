!  ZGETRI_BV: Vector reverse mode for Y = inv(A) (batch cotangents on Y).
!
!  Same as NDIR independent ZGETRI_B with shared inv(A) in A.
!  =====================================================================
SUBROUTINE ZGETRI_BV(N, A, ADB, LDA, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, NDIR
  INTEGER, INTENT(OUT) :: INFO
  COMPLEX*16, INTENT(IN) :: A(LDA, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(INOUT) :: adb(NDIR, LDA, N)
  COMPLEX*16, ALLOCATABLE :: WTMP(:, :)

  INTEGER :: IDIR
  COMPLEX*16, PARAMETER :: ONE = (1.0d0, 0.0d0), MONE = (-1.0d0, 0.0d0), ZERO = (0.0d0, 0.0d0)
  COMPLEX*16 :: adb_dir(LDA, N)

  EXTERNAL :: ZGEMM

  INFO = 0
  IF (N < 0 .OR. NDIR < 1) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF

  ALLOCATE(WTMP(LDA, N))

  DO IDIR = 1, NDIR
    adb_dir(:, :) = adb(IDIR, :, :)
    CALL ZGEMM('C', 'N', N, N, N, ONE, A, LDA, adb_dir, LDA, ZERO, WTMP, LDA)
    CALL ZGEMM('N', 'C', N, N, N, MONE, WTMP, LDA, A, LDA, ZERO, adb_dir, LDA)
    adb(IDIR, :, :) = adb_dir(:, :)
  END DO

  DEALLOCATE(WTMP)

END SUBROUTINE ZGETRI_BV
