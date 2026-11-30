$env:PATH = "C:\msys64\ucrt64\bin;C:\msys64\usr\bin;" + $env:PATH
$exe = "C:\Users\miyukisum\code\mobbrmsd\build_debug\src\mobbrmsd_fortran\test\test_sigma_slice_nmol3_3ddp.exe"
& $exe 2>C:\Users\miyukisum\code\mobbrmsd\sigma_slice_progress.txt > C:\Users\miyukisum\code\mobbrmsd\sigma_slice_out.txt
Write-Host "done"
