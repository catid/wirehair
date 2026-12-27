# Wirehair for Go

Use `github.com/catid/wirehair/bindings/go` to send an object as original packets and on-demand repairs. The package uses cgo and has no external Go module dependencies.

## How do I build the native library?

From the repository root, use Go 1.22 or later with cgo enabled, Bash, a C compiler, a C++20 compiler and an archiver. The [build script](build_native.sh) compiles the codec directly. Run generation again after changing native sources.

```sh
cd bindings/go
go generate ./...
go test -race ./...
go run ./cmd/demo
```

Generation writes `native/libwirehair_v3.a` and the public header. Set `WIREHAIR_SRC_DIR` to the root of another Wirehair checkout before generation to build against it. [The demo](cmd/demo/main.go) drops every fifth original and checks the recovered message with one and four workers.

## How do I recover two missing packets?

This function takes four 8-byte originals. Give it a 32-byte message and it returns the data recovered from IDs 0, 3, 4 and 5. It uses the same [seed-zero prefix](../../docs/math/01-fountain-model-and-precode.md#which-losses-does-seed-zero-cover) as the C++ example.

```go
package example

import (
    "errors"

    wh "github.com/catid/wirehair/bindings/go"
)

func RecoverPair(message []byte) ([]byte, error) {
    desc, err := wh.NewDescriptor(32, 8, 0)
    if err != nil {
        return nil, err
    }
    enc, err := wh.NewEncoder(desc, message, wh.EncoderOptions{})
    if err != nil {
        return nil, err
    }
    defer enc.Close()

    dec, err := wh.NewDecoder(desc, wh.DecoderOptions{})
    if err != nil {
        return nil, err
    }
    defer dec.Close()

    var packet [8]byte
    for _, id := range []uint32{0, 3, 4, 5} {
        n, err := enc.EmitPacketInto(id, packet[:])
        if err != nil {
            return nil, err
        }
        done, err := dec.PushPacket(id, packet[:n])
        if err != nil {
            return nil, err
        }
        if done {
            return dec.Recover()
        }
    }
    return nil, errors.New("need more packets")
}
```

On a real link, send the 32 bytes from `wire, err := desc.Serialize()` after checking `err`. Pass the received slice to `wh.ValidateDescriptor`. If you have a `[32]byte` array named `wire`, use `wh.ValidateDescriptor(wire[:])`.

Check frame integrity and pass the exact received length. `PushPacket` returns `false, nil` while waiting for more data. Start repairs at `K = desc.BlockCount()` and advance to the next unused ID. If repairs 4 and 5 have already gone out and you need another, send 6. Reusing an ID gives the receiver the same equation.

The decoder has **`K + 16` slots** by default, including reservations. On `wh.ErrPoolFull`, commit or abort outstanding slots and call `dec.TryDecode()`. If it still needs data and the pool is full, create a new decoder with a larger allowance, such as `wh.DecoderOptions{MaxExtraRepairs: 32}`, and replay the verified packets. The maximum allowance is 1,024.

## Which buffers can I reuse?

| Operation | Ownership |
| --- | --- |
| `EmitPacketInto` or `EmitRepairInto` | Supply a destination and send only `dst[:n]`. The final original may be short. |
| `EmitRange` or `EmitRepairs` | With `stride == 0`, allocate `int(count) * int(desc.BlockBytes())` bytes for packed repairs. Otherwise require `stride >= int(desc.BlockBytes())` and allocate `int(count) * stride` bytes. For `EmitRepairs`, use `len(ids)` as the count. |
| `ReserveSlot` | Fill `Payload()`, then call `Commit(id, n)` or `Abort()` exactly once. Finish all writes first. Call `TryDecode()` after staging a batch. |
| `MessageView` | Treat the slice as read-only. It keeps its Go storage alive across `Close` and garbage collection. |
| `Recover` or `RecoverInto` | Get an independent copy or reuse your own output slice. |

Copies of a `ReservedSlot` share its state. Stop using the payload at commit, abort or decoder close. Close encoders, decoders, plans and pools explicitly.

<details>
<summary>How do I share work or limit memory?</summary>

Compile a `Plan` with `NewPlan` for a block count and seed, then use `plan.NewEncoder` on matching messages. The plan is immutable and safe to share across goroutines. Closing it prevents new bindings while existing encoders retain their reference.

Use `Workers` for a private pool or share `NewThreadPool(4)` through `Pool`. When sharing a pool, set `Workers` to zero or the pool's worker count. The maximum is 63 workers.

`DecoderOptions.UseExternalOutput` allocates separate padded Go storage. `MaxMemoryBytes` limits the decoder arena plus that output. Zero selects 4 GiB on 64-bit systems or 1 GiB on 32-bit systems.

Use `DecoderRequirements` and `ExternalOutputBytes` to size them separately.

</details>

[Go API](wirehair.go) · [Tests](wirehair_test.go) · [Packet format and error handling](../../docs/USAGE.md)
