{
  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/release-26.05";
    utils.url = "github:numtide/flake-utils";
    naersk.url = "github:nmattia/naersk";
    naersk.inputs.nixpkgs.follows = "nixpkgs";
    rust-overlay.url = "github:oxalica/rust-overlay";
    rust-overlay.inputs.nixpkgs.follows = "nixpkgs";
  };

  outputs =
    {
      self,
      nixpkgs,
      utils,
      naersk,
      rust-overlay,
    }:
    utils.lib.eachDefaultSystem (
      system:
      let
        overlays = [ (import rust-overlay) ];
        pkgs = import nixpkgs { inherit system overlays; };
        rust = pkgs.rust-bin.stable."1.93.1".default.override {
          targets = [ "x86_64-unknown-linux-musl" ];
          extensions = [
            "llvm-tools-preview"
            "rust-analyzer"
          ];
        };

        naersk-lib = naersk.lib."${system}".override {
          cargo = rust;
          rustc = rust;
        };

        mypython = pkgs.python3.withPackages (
          ps: with ps; [
            pytest
            pysam
          ]
        );
        buildInputs = with pkgs; [
          openssl
          # htslib (built by the hts-sys crate) links these C libraries.
          zlib
          bzip2
          xz
        ];
        nativeBuildInputs = with pkgs; [
          pkg-config
          openssl
          perl
          libclang
        ];

        # The hts-sys crate runs bindgen, which needs libclang plus the libc
        # headers on clang's search path (otherwise `#include_next <inttypes.h>`
        # and friends fail inside the sandbox). These env vars are merged into
        # every build below and exported in the dev shell.
        bindgenEnv = {
          LIBCLANG_PATH = "${pkgs.llvmPackages.libclang.lib}/lib";
          BINDGEN_EXTRA_CLANG_ARGS = "-isystem ${pkgs.glibc.dev}/include";
        };
      in
      rec {
        packages.bam-search =
          (naersk-lib.buildPackage ({
            pname = "bam-search";
            root = ./bam-search;
            inherit nativeBuildInputs;
            inherit buildInputs;
            release = true;
            CARGO_PROFILE_RELEASE_debug = "0";
          } // bindgenEnv)).overrideAttrs
            {
              # postInstall = ''
              #   install -Dm644 ${./bam-search/completions/bam-search.fish} \
              #     $out/share/fish/vendor_completions.d/bam-search.fish
              # '';
            };

        packages.bam-search_other_linux =
          (naersk-lib.buildPackage ({
            pname = "bam-search";
            root = ./bam-search;

            nativeBuildInputs = nativeBuildInputs ++ [ pkgs.patchelf ];

            inherit buildInputs;
            release = true;
            CARGO_PROFILE_RELEASE_debug = "0";
          } // bindgenEnv)).overrideAttrs
            {
              postInstall = ''
                patchelf $out/bin/bam-search --set-interpreter "/lib64/ld-linux-x86-64.so.2"
              '';
            };

        packages.bam-search-docker =
          let
            binary = packages.bam-search_other_linux;
          in
          pkgs.dockerTools.buildLayeredImage {
            name = "bam-search";
            tag = "latest";
            contents = [
              pkgs.busybox
              pkgs.glibc
              binary
            ];
            config = {
              Env = [ "PATH=/usr/local/bin:/bin" ];
              Entrypoint = [ "/bin/bam-search" ];
              WorkingDir = "/work";
            };
          };

        packages.check = naersk-lib.buildPackage ({
          src = ./bam-search;
          mode = "check";
          name = "bam-search";
          inherit nativeBuildInputs;
          inherit buildInputs;
        } // bindgenEnv);

        packages.test = naersk-lib.buildPackage ({
          pname = "bam-search";
          root = ./bam-search;
          mode = "test";
          inherit nativeBuildInputs;
          inherit buildInputs;
        } // bindgenEnv);

        defaultPackage = packages.bam-search;

        apps.bam-search = utils.lib.mkApp { drv = packages.bam-search; };
        defaultApp = apps.bam-search;

        devShell = pkgs.mkShell (bindgenEnv // {
          shellHook = ''
            #export RUSTFLAGS="-C link-arg=-fuse-ld=mold"
          '';
          nativeBuildInputs = [
            pkgs.bacon
            pkgs.cargo-nextest
            pkgs.mold
            pkgs.pkg-config
            pkgs.openssl
            pkgs.ripgrep
            mypython
            rust
          ] ++ nativeBuildInputs ++ buildInputs;
        });
      }
    );
}
