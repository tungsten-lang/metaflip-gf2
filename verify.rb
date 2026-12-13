# frozen_string_literal: true

require "digest"
require "zlib"

def check_tensor(path, n, m, p, rank)
  # One output mask for every pair of input coordinates.
  width = m * p
  actual = Array.new(n * m * width, 0)
  count = 0
  previous = nil
  Zlib::GzipReader.open(path) do |stream|
    stream.each_line do |line|
      count += 1
      raise "bad row #{count}" unless /\A[1-9a-f][0-9a-f]*(?: [1-9a-f][0-9a-f]*){2}\n\z/.match?(line)
      term = line.split.map(&:hex)
      raise "terms out of order" if previous && (term <=> previous) <= 0
      previous = term
      u, v, w = term
      raise "mask too wide" if u.bit_length > n * m || v.bit_length > width || w.bit_length > n * p

      columns = []
      until v.zero?
        columns << ((v & -v).bit_length - 1)
        v &= v - 1
      end
      until u.zero?
        offset = ((u & -u).bit_length - 1) * width
        columns.each { |j| actual[offset + j] ^= w }
        u &= u - 1
      end
    end
    raise "trailing data" if stream.unused || !stream.to_io.eof?
  end
  raise "expected #{rank} rows, got #{count}" unless count == rank

  # A[i,j] * B[j,k] contributes exactly once to C[i,k].
  n.times do |i|
    m.times do |j|
      offset = (i * m + j) * width + j * p
      p.times { |k| actual[offset + k] ^= 1 << (i * p + k) }
    end
  end
  raise "tensor identity failed" unless actual.all?(&:zero?)
end

Dir.chdir(__dir__) do
  lines = File.readlines("index.tsv", chomp: true)
  abort "invalid header" unless lines.shift == %w[shape rank field file sha256].join("\t")
  files = []
  lines.each do |line|
    shape, rank, field, path, digest = line.split("\t", -1)
    begin
      raise "bad index" unless line.count("\t") == 4 && field == "GF(2)"
      raise "bad shape" unless /\A[1-9]\d?(?:x[1-9]\d?){2}\z/.match?(shape)
      dims = shape.split("x").map(&:to_i)
      raise "invalid dimensions" unless dims == dims.sort && dims.last <= 32
      raise "bad rank" unless /\A[1-9]\d*\z/.match?(rank)
      raise "bad path" unless path == "coefficients/#{shape}.txt.gz"
      raise "hash mismatch" unless Digest::SHA256.file(path).hexdigest == digest
      check_tensor(path, *dims, rank.to_i)
      files << path
      puts "#{shape} <= #{rank} verified"
    rescue StandardError => e
      abort "#{shape} failed: #{e.message}"
    end
  end
  abort "incomplete or duplicate index" if files.empty? || files.sort != Dir.glob("coefficients/*").sort
  puts "Verified #{files.size} GF(2) certificates."
end
