package main

import (
	"bytes"
	"fmt"
	"log"

	wirehair "github.com/catid/wirehair/bindings/go"
)

func runDemo(k, blockBytes, workers uint32) error {
	msgBytes := uint64(k)*uint64(blockBytes) - 17
	msg := make([]byte, msgBytes)
	for i := range msg {
		msg[i] = byte((i*131 ^ (i >> 7)) & 0xff)
	}

	desc, err := wirehair.NewDescriptor(msgBytes, blockBytes, 1)
	if err != nil {
		return err
	}
	wireDesc, err := desc.Serialize()
	if err != nil {
		return err
	}
	rxDesc, err := wirehair.ValidateDescriptor(wireDesc[:])
	if err != nil {
		return err
	}

	enc, err := wirehair.NewEncoder(desc, msg, wirehair.EncoderOptions{Workers: workers})
	if err != nil {
		return err
	}
	defer enc.Close()

	dec, err := wirehair.NewDecoder(rxDesc, wirehair.DecoderOptions{
		Workers:           workers,
		UseExternalOutput: true,
	})
	if err != nil {
		return err
	}
	defer dec.Close()

	pkt := make([]byte, blockBytes)
	sent, dropped, repairs := uint32(0), uint32(0), uint32(0)
	decoded := false

	// Drop every 5th systematic block (20% loss) and recover with repair packets.
	for id := uint32(0); id < k; id++ {
		if id%5 == 0 {
			dropped++
			continue
		}
		n, err := enc.EmitPacketInto(id, pkt)
		if err != nil {
			return err
		}
		sent++
		ok, err := dec.PushPacket(id, pkt[:n])
		if err != nil {
			return err
		}
		if ok {
			decoded = true
			break
		}
	}

	for rid := k; !decoded; rid++ {
		n, err := enc.EmitRepairInto(rid, pkt)
		if err != nil {
			return err
		}
		sent++
		repairs++
		ok, err := dec.PushPacket(rid, pkt[:n])
		if err != nil {
			return err
		}
		if ok {
			decoded = true
		}
	}

	recovered, err := dec.ExternalOutputView()
	if err != nil {
		return err
	}
	if !bytes.Equal(recovered, msg) {
		return fmt.Errorf("recovered payload mismatch")
	}

	fmt.Printf("[Go   %dT] K=%-6d S=%-4dB  dropped=%-4d repairs=%-4d overhead=%+d  OK (%d B verified)\n",
		workers, k, blockBytes, dropped, repairs, int64(sent)-int64(k), len(recovered))
	return nil
}

func main() {
	fmt.Printf("Wirehair V3 Go demo (active ISA: %s)\n", wirehair.ActiveISAName(wirehair.ISAAuto))
	if err := runDemo(1024, 1408, 1); err != nil {
		log.Fatal(err)
	}
	if err := runDemo(4096, 1408, 4); err != nil {
		log.Fatal(err)
	}
}
