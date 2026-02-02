# Ensure this is a valid Nix file
{ pkgs ? import <nixpkgs> {} }:

pkgs.mkShell {
  buildInputs = [
    (pkgs.python3.withPackages (python3Packages: [
      python3Packages.pandas
      python3Packages.numpy
      python3Packages.matplotlib
      python3Packages.scipy
      python3Packages.keyboard
      python3Packages.pygame
      python3Packages.scikit-learn
    ]))
  ];
}

